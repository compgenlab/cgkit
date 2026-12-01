package samcmd

import (
	"bufio"
	"cmp"
	"fmt"
	"strconv"
	"strings"

	"github.com/compgenlab/cghts/htsio"
	"github.com/compgenlab/cgkit/internal/extsort"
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

// fragmentCodec stores a fragment as one sort-run line: name, mate, flag bits
// (1 secondary, 2 clipped), arrival, sequence, quality, comment. Name,
// sequence and quality never hold a tab; the comment can (tags are
// tab-separated), so it goes last and lines split at most 7 ways.
var fragmentCodec = extsort.Codec[*fragment]{
	Encode: func(w *bufio.Writer, f *fragment) {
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
	},
	Decode: func(line string) (*fragment, error) {
		p := strings.SplitN(line, "\t", 7)
		if len(p) != 7 || len(p[1]) != 1 || len(p[2]) != 1 {
			return nil, fmt.Errorf("malformed line %q", line)
		}
		arrival, err := strconv.ParseInt(p[3], 10, 64)
		if err != nil {
			return nil, fmt.Errorf("malformed line %q", line)
		}
		bits := p[2][0] - '0'
		return &fragment{
			name: p[0], mate: p[1][0] - '0',
			secondary: bits&1 != 0, clipped: bits&2 != 0,
			arrival: arrival, seq: p[4], qual: p[5], comment: p[6],
		}, nil
	},
	Size: func(f *fragment) int {
		return len(f.name) + len(f.comment) + len(f.seq) + len(f.qual) + 96
	},
}

// grouper collects every candidate record and hands them back grouped by read
// name, best record first within each mate, through an external merge sort.
// Nothing is decided about a read until all of its records have been seen,
// so the choice is exact whatever the input order.
type grouper struct {
	sorter  *extsort.Sorter[*fragment]
	arrived int64
}

func newGrouper(memLimit int, tmpDir string) *grouper {
	return &grouper{sorter: extsort.New(compareFragments, fragmentCodec, memLimit, tmpDir)}
}

func (g *grouper) add(f *fragment) error {
	g.arrived++
	f.arrival = g.arrived
	return g.sorter.Add(f)
}

func (g *grouper) remove() { g.sorter.Remove() }

// groups calls fn with every read's records, in name order, each group sorted
// best-first within each mate. The slice is reused between calls.
func (g *grouper) groups(fn func(group []*fragment) error) error {
	var group []*fragment
	flush := func() error {
		if len(group) == 0 {
			return nil
		}
		err := fn(group)
		clear(group)
		group = group[:0]
		return err
	}
	err := g.sorter.Each(func(f *fragment) error {
		if len(group) > 0 && f.name != group[0].name {
			if err := flush(); err != nil {
				return err
			}
		}
		group = append(group, f)
		return nil
	})
	if err != nil {
		return err
	}
	return flush()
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

// isHardClipped reports whether a record's CIGAR hard-clips the read, so its
// SEQ is only part of what was sequenced.
func isHardClipped(rec *htsio.SamRecord) bool {
	return strings.ContainsRune(rec.Cigar, 'H')
}
