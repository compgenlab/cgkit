package samcmd

import (
	"bufio"
	"fmt"
	"hash/fnv"
	"os"
	"path/filepath"
	"slices"
	"strings"

	"github.com/compgenlab/cghts/htsio"
)

// fragment is one read, ready to write: its sequence and quality are already
// back in the read's own orientation, and its comment already formatted.
type fragment struct {
	name, comment, seq, qual string
	mate                     byte // 1 or 2; 0 for a read that is not one of a pair
	arrival                  int  // arrival order, so a spill keeps input order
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

// pairer matches the two reads of each pair from a single pass over an
// alignment file, without needing it grouped by name.
//
// Reads wait in memory for their mate, keyed by name. In a coordinate-sorted
// input each record says where its mate is (RNEXT/PNEXT), so only a read whose
// mate is ahead on the same reference, within window bases, is held there;
// one whose mate is on another reference or far away goes straight to disk
// ("spills"), into one of spillParts files chosen by a hash of its name. A
// read whose mate is already behind it, and not in memory, spills too, since
// that mate either spilled or is missing. Memory is therefore bounded by
// coverage × window rather than by the file, and only discordant pairs touch
// disk. Without coordinate order there is no mate position to go on, so
// every read waits in memory; a name-grouped input keeps that to a handful.
//
// Correctness does not depend on any of those guesses. When memory holds more
// than maxBuffered reads, or the reference changes in sorted input, it is all
// spilled, and at the end whatever is left spills too. Both mates of a pair
// hash to the same spill file, so each file is paired on its own at the end.
// A guess that is wrong costs a disk write, never a pair.
//
// Pairs are emitted when their second read arrives, then from the spill files
// in order, so the output order depends only on the input: an --R1 run and an
// --R2 run of the same input write their pairs in the same order.
type pairer struct {
	coordSorted bool
	window      int
	maxBuffered int

	buf    map[string]*fragment
	bufRef string
	spill  *spillSet

	pair   func(r1, r2 *fragment) error
	single func(f *fragment) error

	arrived                 int
	pairs, singles, spilled int
}

func newPairer(coordSorted bool, window, maxBuffered int, tmpDir string, pair func(r1, r2 *fragment) error, single func(*fragment) error) *pairer {
	return &pairer{
		coordSorted: coordSorted,
		window:      window,
		maxBuffered: maxBuffered,
		buf:         make(map[string]*fragment),
		spill:       &spillSet{tmpDir: tmpDir},
		pair:        pair,
		single:      single,
	}
}

func (p *pairer) emitPair(a, b *fragment) error {
	p.pairs++
	if a.mate == 1 {
		return p.pair(a, b)
	}
	return p.pair(b, a)
}

func (p *pairer) emitSingle(f *fragment) error {
	p.singles++
	return p.single(f)
}

// add takes the next record in input order.
func (p *pairer) add(rec *htsio.SamRecord, f *fragment) error {
	p.arrived++
	f.arrival = p.arrived
	if f.mate == 0 {
		return p.emitSingle(f)
	}
	if m, ok := p.buf[f.name]; ok {
		if m.mate == f.mate {
			return duplicateMateError(f)
		}
		delete(p.buf, f.name)
		return p.emitPair(m, f)
	}

	if p.coordSorted {
		if rec.RefName != p.bufRef {
			// Every read still waiting was expecting a mate on the reference
			// just finished. It is not coming from memory any more.
			if err := p.spillBuffer(); err != nil {
				return err
			}
			p.bufRef = rec.RefName
		}
		if !mateAhead(rec, p.window) {
			p.spilled++
			return p.spill.add(f)
		}
	}

	p.buf[f.name] = f
	if len(p.buf) > p.maxBuffered {
		return p.spillBuffer()
	}
	return nil
}

// mateAhead reports whether rec's mate is on the same reference, at or after
// it, and within window bases: close enough to wait for in memory. Both reads
// of an unmapped pair have reference "*" and position 0, and come together at
// the end of a sorted file, so they count as ahead.
func mateAhead(rec *htsio.SamRecord, window int) bool {
	sameRef := rec.RefNext == "=" || rec.RefNext == rec.RefName
	return sameRef && rec.PosNext >= rec.Pos && rec.PosNext-rec.Pos <= window
}

// spillBuffer moves every read waiting in memory to the spill files, in the
// order they arrived. Not in map order: that is random from run to run, and
// it decides the order pairs and singles come out of the spill files, which
// must not differ between an --R1 run and an --R2 run of the same input.
func (p *pairer) spillBuffer() error {
	waiting := make([]*fragment, 0, len(p.buf))
	for _, f := range p.buf {
		waiting = append(waiting, f)
	}
	slices.SortFunc(waiting, func(a, b *fragment) int { return a.arrival - b.arrival })
	for _, f := range waiting {
		p.spilled++
		if err := p.spill.add(f); err != nil {
			return err
		}
	}
	clear(p.buf)
	return nil
}

// finish spills what is still waiting, then pairs each spill file in turn.
// A read whose mate never appeared (filtered out, or absent from the input)
// is written as a single.
func (p *pairer) finish() error {
	defer p.spill.remove()
	if err := p.spillBuffer(); err != nil {
		return err
	}
	if err := p.spill.closeWriters(); err != nil {
		return err
	}
	for _, path := range p.spill.paths {
		if path == "" {
			continue
		}
		if err := p.pairSpillFile(path); err != nil {
			return err
		}
	}
	return nil
}

// pairSpillFile pairs one spill file in memory. Leftovers are written in the
// order they were spilled, so the output stays a function of the input.
func (p *pairer) pairSpillFile(path string) error {
	fh, err := os.Open(path)
	if err != nil {
		return fmt.Errorf("read spill file: %w", err)
	}
	defer fh.Close()

	waiting := make(map[string]int)
	var order []*fragment
	sc := bufio.NewScanner(fh)
	sc.Buffer(make([]byte, 0, 64*1024), 1<<30)
	for sc.Scan() {
		f, err := parseSpillLine(sc.Text())
		if err != nil {
			return fmt.Errorf("spill file %s: %w", path, err)
		}
		if i, ok := waiting[f.name]; ok {
			m := order[i]
			if m.mate == f.mate {
				return duplicateMateError(f)
			}
			delete(waiting, f.name)
			order[i] = nil
			if err := p.emitPair(m, f); err != nil {
				return err
			}
			continue
		}
		waiting[f.name] = len(order)
		order = append(order, f)
	}
	if err := sc.Err(); err != nil {
		return fmt.Errorf("read spill file: %w", err)
	}
	for _, f := range order {
		if f != nil {
			if err := p.emitSingle(f); err != nil {
				return err
			}
		}
	}
	return nil
}

func duplicateMateError(f *fragment) error {
	return fmt.Errorf("read %q has more than one R%d record; pairing needs one primary record per mate", f.name, f.mate)
}

// spillParts is the number of spill files. Pairing reads one into memory at
// a time, so this divides the memory the final step needs.
const spillParts = 256

// spillSet is the hash-partitioned spill files, created on first use.
type spillSet struct {
	tmpDir string
	dir    string
	paths  [spillParts]string
	files  [spillParts]*os.File
	bufs   [spillParts]*bufio.Writer
}

func (s *spillSet) add(f *fragment) error {
	h := fnv.New32a()
	h.Write([]byte(f.name))
	i := h.Sum32() % spillParts
	if s.bufs[i] == nil {
		if s.dir == "" {
			dir, err := os.MkdirTemp(s.tmpDir, "cgkit-tofastx-")
			if err != nil {
				return fmt.Errorf("create spill directory: %w", err)
			}
			s.dir = dir
		}
		s.paths[i] = filepath.Join(s.dir, fmt.Sprintf("part%03d.tsv", i))
		fh, err := os.Create(s.paths[i])
		if err != nil {
			return fmt.Errorf("create spill file: %w", err)
		}
		s.files[i] = fh
		s.bufs[i] = bufio.NewWriterSize(fh, 64*1024)
	}
	// Name, sequence and quality never contain a tab; the comment can (tags
	// are tab-separated), so it goes last and the parser splits only 5 ways.
	_, err := fmt.Fprintf(s.bufs[i], "%s\t%d\t%s\t%s\t%s\n", f.name, f.mate, f.seq, f.qual, f.comment)
	if err != nil {
		return fmt.Errorf("write spill file: %w", err)
	}
	return nil
}

func (s *spillSet) closeWriters() error {
	for i, b := range s.bufs {
		if b == nil {
			continue
		}
		if err := b.Flush(); err != nil {
			return fmt.Errorf("write spill file: %w", err)
		}
		if err := s.files[i].Close(); err != nil {
			return fmt.Errorf("write spill file: %w", err)
		}
		s.bufs[i] = nil
	}
	return nil
}

func (s *spillSet) remove() {
	for i, f := range s.files {
		if f != nil && s.bufs[i] != nil {
			f.Close()
		}
	}
	if s.dir != "" {
		os.RemoveAll(s.dir)
	}
}

func parseSpillLine(line string) (*fragment, error) {
	parts := strings.SplitN(line, "\t", 5)
	if len(parts) != 5 || (parts[1] != "1" && parts[1] != "2") {
		return nil, fmt.Errorf("malformed line %q", line)
	}
	return &fragment{name: parts[0], mate: parts[1][0] - '0', seq: parts[2], qual: parts[3], comment: parts[4]}, nil
}
