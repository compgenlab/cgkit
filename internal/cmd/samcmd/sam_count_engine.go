package samcmd

import (
	"container/heap"
	"fmt"
	"iter"
	"slices"
	"strconv"

	"github.com/compgenlab/cghts/bed"
	"github.com/compgenlab/cghts/htsio"
)

// Library orientations: how a fragment's strand follows from its reads'.
const (
	libUnstranded = "unstranded"
	libFR         = "FR" // read 1 (or an unpaired read) on the transcript's strand
	libRF         = "RF" // read 1 opposite it (dUTP, Illumina TruSeq stranded)
)

// countEngine assigns the reads of a coordinate-sorted alignment stream to
// features. Each feature counts fragments, not reads: two mates hitting it
// count once.
type countEngine struct {
	orient    string
	unique    bool
	contained bool
	startOnly bool
	pass      func(*htsio.SamRecord) bool

	byRef map[string][]*countFeature // alignment-file contig -> features, by start

	total int64 // fragments with at least one passing, mapped record

	// Per contig.
	feats   []*countFeature
	next    int
	active  []*countFeature
	pending map[mateKey][]*countFeature // features hit by a mate still to come
	expiry  mateHeap
}

// mateKey names the record still to come: its name, its position and its
// mate's. Keying on positions as well as the name keeps a secondary pair
// (when secondaries are counted) from being taken for the primary one.
type mateKey struct {
	name         string
	pos, matePos int
}

type mateExpiry struct {
	pos int // the awaited record's position; past it, it is not coming
	key mateKey
}

type mateHeap []mateExpiry

func (h mateHeap) Len() int           { return len(h) }
func (h mateHeap) Less(i, j int) bool { return h[i].pos < h[j].pos }
func (h mateHeap) Swap(i, j int)      { h[i], h[j] = h[j], h[i] }
func (h *mateHeap) Push(x any)        { *h = append(*h, x.(mateExpiry)) }
func (h *mateHeap) Pop() any {
	old := *h
	x := old[len(old)-1]
	*h = old[:len(old)-1]
	return x
}

// run counts every record. refOrder is the header's contig order, against
// which sortedness is checked.
func (e *countEngine) run(recs iter.Seq2[*htsio.SamRecord, error], refOrder map[string]int) error {
	curRef, curIdx, lastPos := "", -1, -1
	for rec, err := range recs {
		if err != nil {
			return err
		}
		if rec.RefName == "*" || rec.RefName == "" {
			// Unplaced unmapped reads come last in a sorted file; nothing
			// after them can be counted.
			break
		}
		if rec.RefName != curRef {
			idx, ok := refOrder[rec.RefName]
			if !ok {
				return fmt.Errorf("%s:%d: contig %q is not in the header", rec.ReadName, rec.Pos, rec.RefName)
			}
			if idx < curIdx {
				return fmt.Errorf("the alignments are not coordinate-sorted (%s comes after %s); sort with samtools sort", rec.RefName, curRef)
			}
			e.startRef(rec.RefName)
			curRef, curIdx, lastPos = rec.RefName, idx, -1
		}
		if rec.Pos < lastPos {
			return fmt.Errorf("the alignments are not coordinate-sorted (%s:%d after %s:%d); sort with samtools sort",
				rec.RefName, rec.Pos, rec.RefName, lastPos)
		}
		lastPos = rec.Pos
		e.add(rec)
	}
	return nil
}

func (e *countEngine) startRef(ref string) {
	e.feats = e.byRef[ref]
	e.next = 0
	e.active = e.active[:0]
	e.pending = map[mateKey][]*countFeature{}
	e.expiry = e.expiry[:0]
}

// isUnique is ngsutilsj's ReadUtils.isReadUniquelyMapped: NH, else IH, equal
// to 1; with neither, a MAPQ other than 0.
func isUnique(rec *htsio.SamRecord) bool {
	for _, tag := range []string{"NH", "IH"} {
		if t, ok := rec.Tags[tag]; ok {
			n, _ := t.IntValue()
			return n == 1
		}
	}
	return rec.MapQ != 0
}

// fragmentStrand is the strand of the fragment a read comes from, for the
// library's orientation (ngsutilsj's getFragmentEffectiveStrand). Unstranded,
// it is the read's own.
func (e *countEngine) fragmentStrand(rec *htsio.SamRecord) bed.Strand {
	rev := rec.Flag&0x10 != 0
	if e.orient != libUnstranded {
		if rec.Flag&0x1 != 0 && rec.Flag&0x80 != 0 {
			rev = !rev // read 2 comes from the other strand
		}
		if e.orient == libRF {
			rev = !rev
		}
	}
	if rev {
		return bed.StrandMinus
	}
	return bed.StrandPlus
}

// alignedBlocks returns the reference intervals a read's bases align to (M, =
// and X; deletions and skips split them, insertions and clips cover nothing).
func alignedBlocks(rec *htsio.SamRecord) []countBlock {
	ops, err := htsio.ParseCigar(rec.Cigar)
	if err != nil {
		return nil
	}
	var out []countBlock
	pos := rec.AlignStart()
	for _, op := range ops {
		switch op.Op {
		case 'M', '=', 'X':
			if n := len(out); n > 0 && out[n-1].end == pos {
				out[n-1].end += op.Len
			} else {
				out = append(out, countBlock{pos, pos + op.Len})
			}
			pos += op.Len
		case 'D', 'N':
			pos += op.Len
		}
	}
	return out
}

func (e *countEngine) add(rec *htsio.SamRecord) {
	if rec.IsUnmapped() || !e.pass(rec) || (e.unique && !isUnique(rec)) {
		return
	}
	paired := rec.Flag&0x1 != 0
	if e.startOnly && paired && rec.Flag&0x80 != 0 {
		return // only read 1 has the fragment's start
	}
	blocks := alignedBlocks(rec)
	if len(blocks) == 0 {
		return
	}
	pos := rec.AlignStart()

	// Mates awaited before this position were filtered out; forget them.
	for len(e.expiry) > 0 && e.expiry[0].pos < pos {
		delete(e.pending, heap.Pop(&e.expiry).(mateExpiry).key)
	}

	hits := e.hits(rec, blocks)

	// A mate on this contig that has not been seen yet is awaited, so the
	// fragment is counted once. With --startonly read 2 never counts, so
	// there is nothing to wait for.
	matePos := rec.PosNext - 1
	sameRef := rec.RefNext == "=" || rec.RefNext == rec.RefName
	if paired && !e.startOnly && rec.Flag&0x8 == 0 && sameRef {
		if seen, ok := e.pending[mateKey{rec.ReadName, pos, matePos}]; ok {
			delete(e.pending, mateKey{rec.ReadName, pos, matePos})
			for _, f := range hits {
				if !slices.Contains(seen, f) {
					f.count++
				}
			}
			return
		}
		e.total++
		for _, f := range hits {
			f.count++
		}
		if matePos >= pos {
			k := mateKey{rec.ReadName, matePos, pos}
			e.pending[k] = hits
			heap.Push(&e.expiry, mateExpiry{matePos, k})
		}
		return
	}
	e.total++
	for _, f := range hits {
		f.count++
	}
}

// hits returns the features the read counts toward: those whose blocks one of
// its aligned bases falls in, on a matching strand when the library is
// stranded, and subject to --contained and --startonly.
func (e *countEngine) hits(rec *htsio.SamRecord, blocks []countBlock) []*countFeature {
	rs, re := blocks[0].start, blocks[len(blocks)-1].end

	// Reads arrive by start, so a feature ending at or before this one's
	// start is done.
	kept := e.active[:0]
	for _, f := range e.active {
		if f.end > rec.AlignStart() {
			kept = append(kept, f)
		}
	}
	e.active = kept
	for e.next < len(e.feats) && e.feats[e.next].start < re {
		if f := e.feats[e.next]; f.end > rec.AlignStart() {
			e.active = append(e.active, f)
		}
		e.next++
	}

	var strand bed.Strand
	if e.orient != libUnstranded || e.startOnly {
		strand = e.fragmentStrand(rec)
	}
	// ngsutilsj takes the 5' end of a reverse read as its alignment end used
	// as a 0-based coordinate -- one past the last base -- as sam-stats does.
	start5 := rec.AlignStart()
	if strand == bed.StrandMinus {
		start5 = rec.AlignEnd()
	}

	var out []*countFeature
	for _, f := range e.active {
		if f.end <= rs || f.start >= re {
			continue
		}
		if e.orient != libUnstranded && f.strand != bed.StrandNone && f.strand != strand {
			continue
		}
		if e.featureHit(f, blocks, rec, start5) {
			out = append(out, f)
		}
	}
	return out
}

// featureHit reports whether some block of f holds one of the read's aligned
// bases and, with --contained, the read's whole alignment, and with
// --startonly, its 5' end -- all in the same block, as ngsutilsj tests them
// per exon.
func (e *countEngine) featureHit(f *countFeature, blocks []countBlock, rec *htsio.SamRecord, start5 int) bool {
	alnStart, alnEnd := rec.AlignStart(), rec.AlignEnd()
	// First feature block that ends after the read starts.
	i, _ := slices.BinarySearchFunc(f.blocks, blocks[0].start, func(b countBlock, t int) int {
		if b.end <= t {
			return -1
		}
		return 1
	})
	for ; i < len(f.blocks) && f.blocks[i].start < blocks[len(blocks)-1].end; i++ {
		fb := f.blocks[i]
		if e.contained && (alnStart < fb.start || alnEnd > fb.end) {
			continue
		}
		if e.startOnly && (start5 < fb.start || start5 >= fb.end) {
			continue
		}
		for _, b := range blocks {
			if b.start < fb.end && fb.start < b.end {
				return true
			}
		}
	}
	return false
}

// formatNorm writes an FPKM or TPM value.
func formatNorm(v float64) string { return strconv.FormatFloat(v, 'f', 4, 64) }
