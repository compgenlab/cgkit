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

// txModel is one transcript's structure, for deciding whether a fragment could
// have come from it: its exons, sorted and non-overlapping, with the introns
// being the gaps between consecutive ones.
type txModel struct {
	exons []countBlock
	feat  *countFeature // the row it counts on (--level transcript), else nil
}

// countEngine assigns the fragments of a coordinate-sorted alignment stream to
// features. A fragment (a pair, or an unpaired read) is judged whole: each
// mate is examined as it streams past, and the fragment is counted once,
// when its last mate has been seen or given up on.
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
	pending map[mateKey]*fragmentEval // the first mate's evaluation, awaiting its mate
	expiry  mateHeap
}

// fragmentEval is what the reads of one fragment seen so far say about it.
type fragmentEval struct {
	// hits are the features one of its aligned bases falls in (the overlap
	// rule: BED regions, exons, genes). Across mates, a union.
	hits []*countFeature
	// compat are the transcripts every read so far is compatible with (see
	// compatible). Across mates, an intersection. This set is the fragment's
	// equivalence class, which is what an EM over isoforms would consume.
	compat []*txModel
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
	e.flushPending()
	return nil
}

func (e *countEngine) startRef(ref string) {
	e.flushPending()
	e.feats = e.byRef[ref]
	e.next = 0
	e.active = e.active[:0]
	e.pending = map[mateKey]*fragmentEval{}
	e.expiry = e.expiry[:0]
}

// flushPending counts every fragment still waiting for a mate: at the end of
// a contig none is coming.
func (e *countEngine) flushPending() {
	for _, ev := range e.pending {
		e.finish(ev)
	}
	clear(e.pending)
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

// readLayout is a read's alignment cut two ways: blocks are the bases aligned
// to the reference (M, =, X), for the overlap rule; segments are the spans
// between intron skips (N), deletions included, for compatibility.
func readLayout(rec *htsio.SamRecord) (blocks, segments []countBlock) {
	ops, err := htsio.ParseCigar(rec.Cigar)
	if err != nil {
		return nil, nil
	}
	pos := rec.AlignStart()
	segStart := -1
	for _, op := range ops {
		switch op.Op {
		case 'M', '=', 'X', 'D':
			if op.Op != 'D' {
				if n := len(blocks); n > 0 && blocks[n-1].end == pos {
					blocks[n-1].end += op.Len
				} else {
					blocks = append(blocks, countBlock{pos, pos + op.Len})
				}
			}
			if segStart < 0 {
				segStart = pos
			}
			pos += op.Len
		case 'N':
			if segStart >= 0 {
				segments = append(segments, countBlock{segStart, pos})
				segStart = -1
			}
			pos += op.Len
		}
	}
	if segStart >= 0 {
		segments = append(segments, countBlock{segStart, pos})
	}
	return blocks, segments
}

// alignedBlocks returns the reference intervals a read's bases align to.
func alignedBlocks(rec *htsio.SamRecord) []countBlock {
	b, _ := readLayout(rec)
	return b
}

// compatible reports whether a read could have come from transcript t: each
// of its segments lies within a single exon, and each intron skip between two
// segments is exactly one of t's introns -- from the end of one exon to the
// start of the next. A base in an intron (retained-intron evidence), a skip
// t does not have, or a skipped exon all rule t out. Soft clips and
// insertions occupy no reference and are not judged.
func compatible(t *txModel, segments []countBlock) bool {
	prev := -1
	for k, s := range segments {
		// The exon holding the segment's first base.
		j, _ := slices.BinarySearchFunc(t.exons, s.start, func(b countBlock, p int) int {
			if b.end <= p {
				return -1
			}
			return 1
		})
		if j == len(t.exons) || t.exons[j].start > s.start || s.end > t.exons[j].end {
			return false
		}
		if k > 0 && (j != prev+1 || segments[k-1].end != t.exons[prev].end || s.start != t.exons[j].start) {
			return false
		}
		prev = j
	}
	return len(segments) > 0
}

func (e *countEngine) add(rec *htsio.SamRecord) {
	if rec.IsUnmapped() || !e.pass(rec) || (e.unique && !isUnique(rec)) {
		return
	}
	paired := rec.Flag&0x1 != 0
	if e.startOnly && paired && rec.Flag&0x80 != 0 {
		return // only read 1 has the fragment's start
	}
	blocks, segments := readLayout(rec)
	if len(blocks) == 0 {
		return
	}
	pos := rec.AlignStart()

	// Mates awaited before this position were filtered out: those fragments
	// are complete with the one read they have.
	for len(e.expiry) > 0 && e.expiry[0].pos < pos {
		key := heap.Pop(&e.expiry).(mateExpiry).key
		if ev, ok := e.pending[key]; ok {
			delete(e.pending, key)
			e.finish(ev)
		}
	}

	ev := e.evaluate(rec, blocks, segments)

	// A mate on this contig not seen yet is awaited, so the fragment is
	// judged whole. With --startonly read 2 never counts: nothing to wait for.
	matePos := rec.PosNext - 1
	sameRef := rec.RefNext == "=" || rec.RefNext == rec.RefName
	if paired && !e.startOnly && rec.Flag&0x8 == 0 && sameRef {
		if first, ok := e.pending[mateKey{rec.ReadName, pos, matePos}]; ok {
			delete(e.pending, mateKey{rec.ReadName, pos, matePos})
			e.finish(combine(first, ev))
			return
		}
		if matePos >= pos {
			k := mateKey{rec.ReadName, matePos, pos}
			e.pending[k] = ev
			heap.Push(&e.expiry, mateExpiry{matePos, k})
			return
		}
	}
	e.finish(ev)
}

// combine joins two mates' evaluations: a feature either touches counts as
// hit, and only transcripts both fit remain compatible.
func combine(a, b *fragmentEval) *fragmentEval {
	hits := a.hits
	for _, f := range b.hits {
		if !slices.Contains(hits, f) {
			hits = append(hits, f)
		}
	}
	var compat []*txModel
	for _, t := range a.compat {
		if slices.Contains(b.compat, t) {
			compat = append(compat, t)
		}
	}
	return &fragmentEval{hits: hits, compat: compat}
}

// finish counts a complete fragment.
func (e *countEngine) finish(ev *fragmentEval) {
	e.total++
	for _, f := range ev.hits {
		if f.byCompat {
			continue // counted below, by compatibility
		}
		f.count++
		if f.reportIncompat && !slices.ContainsFunc(ev.compat, func(t *txModel) bool { return slices.Contains(f.txs, t) }) {
			f.incompatible++
		}
	}
	// Transcript rows; a gene's own models (feat nil) only answer
	// --incompatible above, and do not make a transcript less unique.
	rows := 0
	for _, t := range ev.compat {
		if t.feat != nil {
			rows++
		}
	}
	for _, t := range ev.compat {
		if t.feat != nil {
			t.feat.count++
			if rows == 1 {
				t.feat.unique++
			}
		}
	}
}

// evaluate examines one read against the active features: the overlap hits
// and, among the transcripts of the features it touches, those it fits.
func (e *countEngine) evaluate(rec *htsio.SamRecord, blocks, segments []countBlock) *fragmentEval {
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

	ev := &fragmentEval{}
	for _, f := range e.active {
		if f.end <= rs || f.start >= re {
			continue
		}
		if e.orient != libUnstranded && f.strand != bed.StrandNone && f.strand != strand {
			continue
		}
		if !e.featureHit(f, blocks, rec, start5) {
			continue
		}
		ev.hits = append(ev.hits, f)
		for _, t := range f.txs {
			if compatible(t, segments) {
				ev.compat = append(ev.compat, t)
			}
		}
	}
	return ev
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
