package samcmd

import (
	"fmt"
	"iter"
	"math/rand"
	"slices"
	"strings"
	"testing"

	"github.com/compgenlab/cghts/bed"
	"github.com/compgenlab/cghts/htsio"
)

// bruteCount is ngsutilsj bam-count's algorithm, taken literally: for each
// feature, every passing read with an aligned base in one of its blocks (on
// the right strand), each read name once. The streaming engine must agree with
// it for any sorted input.
func bruteCount(f *countFeature, recs []*htsio.SamRecord, e *countEngine) int64 {
	names := map[string]bool{}
	for _, rec := range recs {
		if rec.IsUnmapped() || !e.pass(rec) || names[rec.ReadName] {
			continue
		}
		if e.orient != libUnstranded && f.strand != bed.StrandNone {
			// Written out here rather than calling the engine's rule: FR puts
			// read 1 (or an unpaired read) on the feature's strand and read 2
			// opposite; RF the reverse.
			onPlus := rec.Flag&0x10 == 0
			if rec.Flag&0x80 != 0 {
				onPlus = !onPlus
			}
			if e.orient == libRF {
				onPlus = !onPlus
			}
			if onPlus != (f.strand == bed.StrandPlus) {
				continue
			}
		}
		hit := false
		for _, fb := range f.blocks {
			for _, b := range alignedBlocks(rec) {
				if b.start < fb.end && fb.start < b.end {
					hit = true
				}
			}
		}
		if hit {
			names[rec.ReadName] = true
		}
	}
	return int64(len(names))
}

func randomCigar(r *rand.Rand) string {
	var b strings.Builder
	if r.Intn(4) == 0 {
		fmt.Fprintf(&b, "%dS", 1+r.Intn(5))
	}
	fmt.Fprintf(&b, "%dM", 1+r.Intn(40))
	for n := r.Intn(3); n > 0; n-- {
		switch r.Intn(3) {
		case 0:
			fmt.Fprintf(&b, "%dN", 1+r.Intn(200))
		case 1:
			fmt.Fprintf(&b, "%dD", 1+r.Intn(5))
		default:
			fmt.Fprintf(&b, "%dI", 1+r.Intn(5))
		}
		fmt.Fprintf(&b, "%dM", 1+r.Intn(40))
	}
	return b.String()
}

func TestSamCountMatchesBruteForce(t *testing.T) {
	for seed := int64(1); seed <= 200; seed++ {
		r := rand.New(rand.NewSource(seed))
		var recs []*htsio.SamRecord
		for i := 0; i < 60; i++ {
			name := fmt.Sprintf("q%d", i)
			pos := 1 + r.Intn(1500)
			mapq := 60
			if r.Intn(8) == 0 {
				mapq = 0
			}
			if r.Intn(2) == 0 {
				recs = append(recs, &htsio.SamRecord{ReadName: name, Flag: 0x10 * r.Intn(2), RefName: "chr1",
					Pos: pos, MapQ: mapq, Cigar: randomCigar(r), RefNext: "*"})
				continue
			}
			mpos := pos + r.Intn(400)
			rev := r.Intn(2) == 0
			// One mate forward, the other reverse; 0x20 is the mate's strand.
			f1, f2 := 0x1|0x2|0x40, 0x1|0x2|0x80
			if rev {
				f1 |= 0x10
				f2 |= 0x20
			} else {
				f1 |= 0x20
				f2 |= 0x10
			}
			recs = append(recs,
				&htsio.SamRecord{ReadName: name, Flag: f1, RefName: "chr1", Pos: pos, MapQ: mapq, Cigar: randomCigar(r), RefNext: "=", PosNext: mpos},
				&htsio.SamRecord{ReadName: name, Flag: f2, RefName: "chr1", Pos: mpos, MapQ: 60, Cigar: randomCigar(r), RefNext: "=", PosNext: pos})
		}
		slices.SortStableFunc(recs, func(a, b *htsio.SamRecord) int { return a.Pos - b.Pos })

		var feats []*countFeature
		for i := 0; i < 25; i++ {
			f := &countFeature{ref: "chr1", strand: []bed.Strand{bed.StrandPlus, bed.StrandMinus, bed.StrandNone}[r.Intn(3)]}
			s := r.Intn(1800)
			for n := 1 + r.Intn(4); n > 0; n-- {
				f.blocks = append(f.blocks, countBlock{s, s + 1 + r.Intn(150)})
				s += r.Intn(300)
			}
			f.finish()
			feats = append(feats, f)
		}
		sorted := slices.Clone(feats)
		slices.SortStableFunc(sorted, func(a, b *countFeature) int { return a.start - b.start })

		orient := []string{libUnstranded, libFR, libRF}[r.Intn(3)]
		filt := htsio.NewSamReaderOpts()
		filt.MinMapQ(1)
		e := &countEngine{orient: orient, pass: filt.PassesFilters, byRef: map[string][]*countFeature{"chr1": sorted}}
		var seq iter.Seq2[*htsio.SamRecord, error] = func(yield func(*htsio.SamRecord, error) bool) {
			for _, rec := range recs {
				if !yield(rec, nil) {
					return
				}
			}
		}
		if err := e.run(seq, map[string]int{"chr1": 0}); err != nil {
			t.Fatalf("seed %d: %v", seed, err)
		}
		for i, f := range feats {
			if want := bruteCount(f, recs, e); f.count != want {
				t.Fatalf("seed %d (%s): feature %d %v strand %s: count %d, brute force %d",
					seed, orient, i, f.blocks, f.strand, f.count, want)
			}
		}
		names := map[string]bool{}
		for _, rec := range recs {
			if e.pass(rec) && len(alignedBlocks(rec)) > 0 {
				names[rec.ReadName] = true
			}
		}
		if e.total != int64(len(names)) {
			t.Fatalf("seed %d: total %d, want %d passing fragments", seed, e.total, len(names))
		}
	}
}
