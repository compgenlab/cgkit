package samcmd

import (
	"bufio"
	"cmp"
	"compress/gzip"
	"container/heap"
	"fmt"
	"os"
	"path/filepath"
	"slices"
	"strconv"
	"strings"

	"github.com/compgenlab/cghts/htsio"
)

// fragment is one candidate record for a read, ready to write: its sequence
// and quality are already back in the read's own orientation, and its comment
// already formatted.
type fragment struct {
	name, comment, seq, qual string
	mate                     byte // 1 or 2; 0 for a read that is not one of a pair
	secondary                bool // flag 0x100
	clipped                  bool // hard-clipped: SEQ is only part of the read
	arrival                  int64
}

// mateOf returns 1 for the first read of a pair, 2 for the second, and 0 for
// anything that cannot be paired: a read not flagged paired (0x1), or one
// flagged as both mates or neither.
func mateOf(flag int) byte {
	if flag&0x1 == 0 {
		return 0
	}
	switch flag & 0xC0 {
	case 0x40:
		return 1
	case 0x80:
		return 2
	}
	return 0
}

// compareFragments is the order records are grouped and chosen in: by name,
// then mate, then best record first. Best is the record that is most surely
// the read as sequenced: whole (not hard-clipped) before clipped, primary
// before secondary, longer sequence before shorter, and finally the earlier
// record in the input. The last key makes the order total, so the output is
// a function of the input alone and an --R1 run and an --R2 run line up.
func compareFragments(a, b *fragment) int {
	if c := strings.Compare(a.name, b.name); c != 0 {
		return c
	}
	if c := cmp.Compare(a.mate, b.mate); c != 0 {
		return c
	}
	if a.clipped != b.clipped {
		if a.clipped {
			return 1
		}
		return -1
	}
	if a.secondary != b.secondary {
		if a.secondary {
			return 1
		}
		return -1
	}
	if c := cmp.Compare(len(b.seq), len(a.seq)); c != 0 {
		return c
	}
	return cmp.Compare(a.arrival, b.arrival)
}

// size approximates the memory a buffered fragment holds.
func (f *fragment) size() int {
	return len(f.name) + len(f.comment) + len(f.seq) + len(f.qual) + 96
}

// mergeFanIn is how many sorted runs one merge reads at a time. More runs than
// this are merged in levels, which keeps open files well under common limits.
// A variable so a test can force a multi-level merge.
var mergeFanIn = 64

// grouper collects every candidate record and hands them back grouped by read
// name, best record first within each mate: an external merge sort. Records
// fill memory up to memLimit bytes, are sorted and written to a run file, and
// the runs are merged at the end. Nothing is decided about a read until all of
// its records have been seen, so the choice is exact whatever the input order;
// if everything fits in memory, no file is written at all.
type grouper struct {
	memLimit int
	tmpDir   string

	buf      []*fragment
	bufBytes int
	arrived  int64

	dir  string
	runs []string
	next int // run file counter
}

func newGrouper(memLimit int, tmpDir string) *grouper {
	return &grouper{memLimit: memLimit, tmpDir: tmpDir}
}

func (g *grouper) add(f *fragment) error {
	g.arrived++
	f.arrival = g.arrived
	g.buf = append(g.buf, f)
	g.bufBytes += f.size()
	if g.bufBytes >= g.memLimit {
		return g.flushRun()
	}
	return nil
}

func (g *grouper) newRunPath() (string, error) {
	if g.dir == "" {
		dir, err := os.MkdirTemp(g.tmpDir, "cgkit-tofastx-")
		if err != nil {
			return "", fmt.Errorf("create sort directory: %w", err)
		}
		g.dir = dir
	}
	g.next++
	return filepath.Join(g.dir, fmt.Sprintf("run%06d.tsv.gz", g.next)), nil
}

// flushRun sorts the buffer and writes it as a run.
func (g *grouper) flushRun() error {
	if len(g.buf) == 0 {
		return nil
	}
	slices.SortFunc(g.buf, compareFragments)
	path, err := g.newRunPath()
	if err != nil {
		return err
	}
	if err := writeRun(path, slices.Values(g.buf)); err != nil {
		return err
	}
	g.runs = append(g.runs, path)
	clear(g.buf)
	g.buf = g.buf[:0]
	g.bufBytes = 0
	return nil
}

// remove deletes the run files. Safe to call more than once.
func (g *grouper) remove() {
	if g.dir != "" {
		os.RemoveAll(g.dir)
		g.dir = ""
	}
}

// groups calls fn with every read's records, in name order, each group sorted
// best-first within each mate. The slice is reused between calls.
func (g *grouper) groups(fn func(group []*fragment) error) error {
	defer g.remove()

	var next func() (*fragment, error)
	if len(g.runs) == 0 {
		// Everything fit in memory: sort it there and touch no disk.
		slices.SortFunc(g.buf, compareFragments)
		i := 0
		next = func() (*fragment, error) {
			if i == len(g.buf) {
				return nil, nil
			}
			i++
			return g.buf[i-1], nil
		}
	} else {
		if err := g.flushRun(); err != nil {
			return err
		}
		for len(g.runs) > mergeFanIn {
			if err := g.mergeLevel(); err != nil {
				return err
			}
		}
		m, err := openMerge(g.runs)
		if err != nil {
			return err
		}
		defer m.close()
		next = m.next
	}

	var group []*fragment
	for {
		f, err := next()
		if err != nil {
			return err
		}
		if f == nil || (len(group) > 0 && f.name != group[0].name) {
			if len(group) > 0 {
				if err := fn(group); err != nil {
					return err
				}
			}
			clear(group)
			group = group[:0]
		}
		if f == nil {
			return nil
		}
		group = append(group, f)
	}
}

// mergeLevel merges the runs mergeFanIn at a time into fewer, longer runs.
func (g *grouper) mergeLevel() error {
	var merged []string
	for len(g.runs) > 0 {
		n := min(mergeFanIn, len(g.runs))
		batch := g.runs[:n]
		g.runs = g.runs[n:]
		m, err := openMerge(batch)
		if err != nil {
			return err
		}
		path, err := g.newRunPath()
		if err != nil {
			m.close()
			return err
		}
		var readErr error
		werr := writeRun(path, func(yield func(*fragment) bool) {
			for {
				f, err := m.next()
				if err != nil {
					readErr = err
					return
				}
				if f == nil || !yield(f) {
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
	g.runs = merged
	return nil
}

// Run files are gzip-compressed, one record per line. Name, sequence and
// quality never hold a tab or newline; the comment can hold tabs (tags are
// tab-separated), so it goes last and lines split at most 7 ways. Every
// record spilled is written once per merge level, so the runs are always
// compressed, at the fastest level: sequence and quality shrink by 3-4x for
// little CPU next to decoding the BAM.
func writeRun(path string, frags func(yield func(*fragment) bool)) error {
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
	var werr error
	for f := range frags {
		var bits byte = '0'
		if f.secondary {
			bits |= 1
		}
		if f.clipped {
			bits |= 2
		}
		w.WriteString(f.name)
		w.WriteByte('\t')
		w.WriteByte('0' + f.mate)
		w.WriteByte('\t')
		w.WriteByte(bits)
		w.WriteByte('\t')
		w.WriteString(strconv.FormatInt(f.arrival, 10))
		w.WriteByte('\t')
		w.WriteString(f.seq)
		w.WriteByte('\t')
		w.WriteString(f.qual)
		w.WriteByte('\t')
		w.WriteString(f.comment)
		if _, werr = w.WriteString("\n"); werr != nil {
			break
		}
	}
	if werr == nil {
		werr = w.Flush()
	}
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

func parseRunLine(line string) (*fragment, error) {
	p := strings.SplitN(line, "\t", 7)
	if len(p) != 7 || len(p[1]) != 1 || len(p[2]) != 1 {
		return nil, fmt.Errorf("malformed sort run line %q", line)
	}
	arrival, err := strconv.ParseInt(p[3], 10, 64)
	if err != nil {
		return nil, fmt.Errorf("malformed sort run line %q", line)
	}
	bits := p[2][0] - '0'
	return &fragment{
		name: p[0], mate: p[1][0] - '0',
		secondary: bits&1 != 0, clipped: bits&2 != 0,
		arrival: arrival, seq: p[4], qual: p[5], comment: p[6],
	}, nil
}

// runReader streams one run file.
type runReader struct {
	fh   *os.File
	gz   *gzip.Reader
	sc   *bufio.Scanner
	head *fragment
}

func (r *runReader) advance() error {
	if !r.sc.Scan() {
		r.head = nil
		if err := r.sc.Err(); err != nil {
			return fmt.Errorf("read sort run: %w", err)
		}
		return nil
	}
	f, err := parseRunLine(r.sc.Text())
	if err != nil {
		return err
	}
	r.head = f
	return nil
}

// merger is a k-way merge of sorted runs.
type merger struct{ h runHeap }

type runHeap []*runReader

func (h runHeap) Len() int           { return len(h) }
func (h runHeap) Less(i, j int) bool { return compareFragments(h[i].head, h[j].head) < 0 }
func (h runHeap) Swap(i, j int)      { h[i], h[j] = h[j], h[i] }
func (h *runHeap) Push(x any)        { *h = append(*h, x.(*runReader)) }
func (h *runHeap) Pop() any {
	old := *h
	x := old[len(old)-1]
	*h = old[:len(old)-1]
	return x
}

func openMerge(paths []string) (*merger, error) {
	m := &merger{}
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
		r := &runReader{fh: fh, gz: gz, sc: sc}
		if err := r.advance(); err != nil {
			fh.Close()
			m.close()
			return nil, err
		}
		if r.head == nil {
			fh.Close()
			continue
		}
		m.h = append(m.h, r)
	}
	heap.Init(&m.h)
	return m, nil
}

// next returns the smallest remaining fragment, or nil when all runs are done.
func (m *merger) next() (*fragment, error) {
	if len(m.h) == 0 {
		return nil, nil
	}
	r := m.h[0]
	f := r.head
	if err := r.advance(); err != nil {
		return nil, err
	}
	if r.head == nil {
		r.fh.Close()
		heap.Pop(&m.h)
	} else {
		heap.Fix(&m.h, 0)
	}
	return f, nil
}

func (m *merger) close() {
	for _, r := range m.h {
		r.fh.Close()
	}
	m.h = nil
}

// readChoice is what one read's group comes down to: the best record for each
// mate (index 0 for an unpaired read), and how many records were passed over.
type readChoice struct {
	best       [3]*fragment
	duplicates int // other whole primary records for a mate already chosen
	fallbacks  int // mates written from a secondary or clipped record
}

// chooseRecords picks, from a group sorted by compareFragments, the first
// (best) record of each mate. A whole primary record not chosen is a
// duplicate. A secondary one not chosen is just an alternative alignment, and
// a hard-clipped primary passed over for a whole record is only part of the
// read; neither is a duplicate.
func chooseRecords(group []*fragment) readChoice {
	var c readChoice
	for _, f := range group {
		if c.best[f.mate] == nil {
			c.best[f.mate] = f
			if f.secondary || f.clipped {
				c.fallbacks++
			}
			continue
		}
		if !f.secondary && !f.clipped {
			c.duplicates++
		}
	}
	return c
}

// parseByteSize parses a size such as 512M, 2G, 64K or a plain byte count.
func parseByteSize(s string) (int, error) {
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
		return 0, fmt.Errorf("invalid size %q (want e.g. 512M, 2G)", s)
	}
	return n * mult, nil
}

// isHardClipped reports whether a record's CIGAR hard-clips the read, so its
// SEQ is only part of what was sequenced.
func isHardClipped(rec *htsio.SamRecord) bool {
	return strings.ContainsRune(rec.Cigar, 'H')
}
