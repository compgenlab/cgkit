// Package extsort is an external merge sort for records that do not fit in
// memory: records fill a memory budget, are sorted and written to a
// gzip-compressed run file, and the runs are k-way merged at the end. If
// everything fits in memory, no file is written at all.
//
// Each record is stored as one line, so a record of any length (a 250 kb
// nanopore read, a chromosome) goes through the same path as a short one, up
// to a 1 GB line.
package extsort

import (
	"bufio"
	"compress/gzip"
	"container/heap"
	"fmt"
	"os"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
)

// Codec stores a record as one line of a run file.
type Codec[T any] struct {
	// Encode writes v without a trailing newline; it must not write '\n'.
	// Write errors surface when the run is flushed.
	Encode func(w *bufio.Writer, v T)
	// Decode parses a line Encode wrote.
	Decode func(line string) (T, error)
	// Size approximates the memory v holds while buffered.
	Size func(v T) int
}

// FanIn is how many runs one merge reads at a time. More runs than this are
// merged in levels, which keeps open files well under common limits. A
// variable so a test can force a multi-level merge.
var FanIn = 64

// Sorter sorts records of type T by Compare.
//
// Compare should be a total order -- no two distinct records equal -- for the
// output to be a function of the input alone: records that compare equal come
// out in whatever order the runs and the merge leave them. The usual way to
// make an order total is to break ties on each record's position in the input.
type Sorter[T any] struct {
	compare  func(a, b T) int
	codec    Codec[T]
	memLimit int
	tmpDir   string

	buf      []T
	bufBytes int

	dir  string
	runs []string
	next int // run file counter
}

// New returns a Sorter that buffers about memLimit bytes of records before
// spilling a run to a new directory under tmpDir ("" for the system default).
func New[T any](compare func(a, b T) int, codec Codec[T], memLimit int, tmpDir string) *Sorter[T] {
	return &Sorter[T]{compare: compare, codec: codec, memLimit: memLimit, tmpDir: tmpDir}
}

// Add adds a record.
func (s *Sorter[T]) Add(v T) error {
	s.buf = append(s.buf, v)
	s.bufBytes += s.codec.Size(v)
	if s.bufBytes >= s.memLimit {
		return s.flushRun()
	}
	return nil
}

// Runs reports how many run files have been written so far.
func (s *Sorter[T]) Runs() int { return s.next }

// Remove deletes the run files. Safe to call more than once; Each calls it.
func (s *Sorter[T]) Remove() {
	if s.dir != "" {
		os.RemoveAll(s.dir)
		s.dir = ""
	}
}

// Each calls fn with every record in sorted order, then removes the run
// files. It stops at the first error.
func (s *Sorter[T]) Each(fn func(T) error) error {
	defer s.Remove()
	if len(s.runs) == 0 {
		// Everything fit in memory: sort it there and touch no disk.
		slices.SortFunc(s.buf, s.compare)
		for _, v := range s.buf {
			if err := fn(v); err != nil {
				return err
			}
		}
		return nil
	}
	if err := s.flushRun(); err != nil {
		return err
	}
	for len(s.runs) > FanIn {
		if err := s.mergeLevel(); err != nil {
			return err
		}
	}
	m, err := s.openMerge(s.runs)
	if err != nil {
		return err
	}
	defer m.close()
	for {
		v, ok, err := m.pop()
		if err != nil {
			return err
		}
		if !ok {
			return nil
		}
		if err := fn(v); err != nil {
			return err
		}
	}
}

func (s *Sorter[T]) newRunPath() (string, error) {
	if s.dir == "" {
		dir, err := os.MkdirTemp(s.tmpDir, "cgkit-sort-")
		if err != nil {
			return "", fmt.Errorf("create sort directory: %w", err)
		}
		s.dir = dir
	}
	s.next++
	return filepath.Join(s.dir, fmt.Sprintf("run%06d.gz", s.next)), nil
}

// flushRun sorts the buffer and writes it as a run.
func (s *Sorter[T]) flushRun() error {
	if len(s.buf) == 0 {
		return nil
	}
	slices.SortFunc(s.buf, s.compare)
	path, err := s.newRunPath()
	if err != nil {
		return err
	}
	if err := s.writeRun(path, slices.Values(s.buf)); err != nil {
		return err
	}
	s.runs = append(s.runs, path)
	clear(s.buf)
	s.buf = s.buf[:0]
	s.bufBytes = 0
	return nil
}

// mergeLevel merges the runs FanIn at a time into fewer, longer runs.
func (s *Sorter[T]) mergeLevel() error {
	var merged []string
	for len(s.runs) > 0 {
		n := min(FanIn, len(s.runs))
		batch := s.runs[:n]
		s.runs = s.runs[n:]
		m, err := s.openMerge(batch)
		if err != nil {
			return err
		}
		path, err := s.newRunPath()
		if err != nil {
			m.close()
			return err
		}
		var readErr error
		werr := s.writeRun(path, func(yield func(T) bool) {
			for {
				v, ok, err := m.pop()
				if err != nil {
					readErr = err
					return
				}
				if !ok || !yield(v) {
					return
				}
			}
		})
		m.close()
		if readErr != nil {
			return readErr
		}
		if werr != nil {
			return werr
		}
		for _, p := range batch {
			os.Remove(p)
		}
		merged = append(merged, path)
	}
	s.runs = merged
	return nil
}

// writeRun writes records one per line, gzip-compressed. Every record spilled
// is written once per merge level, so runs are always compressed, at the
// fastest level: sequence and quality shrink 3-4x for little CPU.
func (s *Sorter[T]) writeRun(path string, vals func(yield func(T) bool)) error {
	fh, err := os.Create(path)
	if err != nil {
		return fmt.Errorf("create sort run: %w", err)
	}
	gz, err := gzip.NewWriterLevel(fh, gzip.BestSpeed)
	if err != nil {
		fh.Close()
		return fmt.Errorf("create sort run: %w", err)
	}
	w := bufio.NewWriterSize(gz, 256*1024)
	for v := range vals {
		s.codec.Encode(w, v)
		w.WriteByte('\n')
	}
	werr := w.Flush()
	if cerr := gz.Close(); werr == nil {
		werr = cerr
	}
	if cerr := fh.Close(); werr == nil {
		werr = cerr
	}
	if werr != nil {
		return fmt.Errorf("write sort run: %w", werr)
	}
	return nil
}

// runReader streams one run file.
type runReader[T any] struct {
	fh   *os.File
	sc   *bufio.Scanner
	head T
}

// merger is a k-way merge of sorted runs.
type merger[T any] struct {
	readers []*runReader[T]
	compare func(a, b T) int
	decode  func(string) (T, error)
}

func (m *merger[T]) Len() int { return len(m.readers) }
func (m *merger[T]) Less(i, j int) bool {
	return m.compare(m.readers[i].head, m.readers[j].head) < 0
}
func (m *merger[T]) Swap(i, j int) { m.readers[i], m.readers[j] = m.readers[j], m.readers[i] }
func (m *merger[T]) Push(x any)    { m.readers = append(m.readers, x.(*runReader[T])) }
func (m *merger[T]) Pop() any {
	x := m.readers[len(m.readers)-1]
	m.readers = m.readers[:len(m.readers)-1]
	return x
}

// advance moves r to its next record, reporting false at the end of the run.
func (m *merger[T]) advance(r *runReader[T]) (bool, error) {
	if !r.sc.Scan() {
		if err := r.sc.Err(); err != nil {
			return false, fmt.Errorf("read sort run: %w", err)
		}
		return false, nil
	}
	v, err := m.decode(r.sc.Text())
	if err != nil {
		return false, fmt.Errorf("read sort run: %w", err)
	}
	r.head = v
	return true, nil
}

func (s *Sorter[T]) openMerge(paths []string) (*merger[T], error) {
	m := &merger[T]{compare: s.compare, decode: s.codec.Decode}
	for _, p := range paths {
		fh, err := os.Open(p)
		if err != nil {
			m.close()
			return nil, fmt.Errorf("open sort run: %w", err)
		}
		gz, err := gzip.NewReader(bufio.NewReaderSize(fh, 256*1024))
		if err != nil {
			fh.Close()
			m.close()
			return nil, fmt.Errorf("open sort run: %w", err)
		}
		sc := bufio.NewScanner(gz)
		// A long read's line holds its sequence and quality: allow up to 1 GB.
		sc.Buffer(make([]byte, 0, 256*1024), 1<<30)
		r := &runReader[T]{fh: fh, sc: sc}
		ok, err := m.advance(r)
		if err != nil || !ok {
			fh.Close()
			if err != nil {
				m.close()
				return nil, err
			}
			continue
		}
		m.readers = append(m.readers, r)
	}
	heap.Init(m)
	return m, nil
}

// pop returns the smallest remaining record, or false when all runs are done.
func (m *merger[T]) pop() (T, bool, error) {
	var zero T
	if len(m.readers) == 0 {
		return zero, false, nil
	}
	r := m.readers[0]
	v := r.head
	ok, err := m.advance(r)
	if err != nil {
		return zero, false, err
	}
	if ok {
		heap.Fix(m, 0)
	} else {
		r.fh.Close()
		heap.Pop(m)
	}
	return v, true, nil
}

func (m *merger[T]) close() {
	for _, r := range m.readers {
		r.fh.Close()
	}
	m.readers = nil
}

// ParseSize parses a size such as 768M, 2G, 64K or a plain byte count.
func ParseSize(s string) (int, error) {
	t := strings.ToUpper(strings.TrimSpace(s))
	t = strings.TrimSuffix(t, "B")
	mult := 1
	switch {
	case strings.HasSuffix(t, "K"):
		mult, t = 1<<10, t[:len(t)-1]
	case strings.HasSuffix(t, "M"):
		mult, t = 1<<20, t[:len(t)-1]
	case strings.HasSuffix(t, "G"):
		mult, t = 1<<30, t[:len(t)-1]
	}
	n, err := strconv.Atoi(t)
	if err != nil || n < 1 {
		return 0, fmt.Errorf("invalid size %q (want e.g. 768M, 2G)", s)
	}
	return n * mult, nil
}

// MemHelp explains a --sort-mem default in reads, for flag help. A buffered
// sequence record costs about its name, sequence, quality and comment plus
// ~96 bytes; 768M is samtools sort's default.
const MemHelp = "768M holds about 1.8 million 150 bp reads or 40,000 10 kb reads (process peak is about 1.5-2x this)"
