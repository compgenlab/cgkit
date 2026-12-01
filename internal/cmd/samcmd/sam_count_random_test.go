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

// coveredBases is every reference base a read covers (M, D, =, X), walked
// base by base -- an independent reading of the cigar.
func coveredBases(rec *htsio.SamRecord) map[int]bool {
	ops, _ := htsio.ParseCigar(rec.Cigar)
	out := map[int]bool{}
	pos := rec.Pos - 1
	for _, op := range ops {
		for i := 0; i < op.Len; i++ {
			switch op.Op {
			case 'M', 'D', '=', 'X':
				out[pos] = true
				pos++
			case 'N':
				pos++
			}
		}
	}
	return out
}

// bruteCompatible is the definition, not the algorithm: a read fits a
// transcript when, over the read's own span, the bases it covers are exactly
// the transcript's exonic bases.
func bruteCompatible(exons []countBlock, rec *htsio.SamRecord) bool {
	cov := coveredBases(rec)
	lo, hi := 1<<30, -1
	for p := range cov {
		lo, hi = min(lo, p), max(hi, p)
	}
	for p := lo; p <= hi; p++ {
		exonic := false
		for _, e := range exons {
			if e.start <= p && p < e.end {
				exonic = true
			}
		}
		if exonic != cov[p] {
			return false
		}
	}
	return len(cov) > 0
}

// readFrom samples a read of length n starting at transcript offset off,
// written as the genomic cigar a spliced aligner would give it.
func readFrom(r *rand.Rand, exons []countBlock, off, n int) (pos int, cigar string) {
	var b strings.Builder
	pos = -1
	prevEnd := -1
	for _, e := range exons {
		l := e.end - e.start
		if off >= l {
			off -= l
			continue
		}
		s := e.start + off
		take := min(n, e.end-s)
		off = 0
		if pos < 0 {
			pos = s
		} else {
			fmt.Fprintf(&b, "%dN", s-prevEnd)
		}
		if take >= 5 && r.Intn(4) == 0 { // a deletion inside the exon
			a := 1 + r.Intn(take-3)
			fmt.Fprintf(&b, "%dM2D%dM", a, take-a-2)
		} else {
			fmt.Fprintf(&b, "%dM", take)
		}
		prevEnd = s + take
		n -= take
		if n == 0 {
			break
		}
	}
	return pos, b.String()
}

func TestSamCountCompatibilityMatchesBruteForce(t *testing.T) {
	for seed := int64(1); seed <= 300; seed++ {
		r := rand.New(rand.NewSource(seed))
		type gene struct {
			strand bed.Strand
			txs    [][]countBlock
			feat   *countFeature
		}
		var genes []*gene
		var txFeats []*countFeature
		for g := 0; g < 4; g++ {
			gn := &gene{strand: []bed.Strand{bed.StrandPlus, bed.StrandMinus}[r.Intn(2)]}
			base := r.Intn(1500)
			var all []countBlock
			for k := 1 + r.Intn(3); k > 0; k-- {
				var ex []countBlock
				s := base + r.Intn(40)
				for n := 1 + r.Intn(4); n > 0; n-- {
					e := s + 20 + r.Intn(80)
					ex = append(ex, countBlock{s, e})
					s = e + 10 + r.Intn(120)
				}
				if r.Intn(5) == 0 && len(ex) > 1 { // retain the first intron
					ex = append([]countBlock{{ex[0].start, ex[1].end}}, ex[2:]...)
				}
				gn.txs = append(gn.txs, ex)
				all = append(all, ex...)
				tf := &countFeature{ref: "chr1", strand: gn.strand, blocks: slices.Clone(ex), byCompat: true}
				tf.finish()
				tf.txs = []*txModel{newTxModel(tf.blocks, tf)}
				txFeats = append(txFeats, tf)
			}
			gf := &countFeature{ref: "chr1", strand: gn.strand, blocks: all, reportIncompat: true}
			gf.finish()
			for _, ex := range gn.txs {
				gf.txs = append(gf.txs, newTxModel(ex, nil))
			}
			gn.feat = gf
			genes = append(genes, gn)
		}

		sample := func() (int, string) {
			g := genes[r.Intn(len(genes))]
			ex := g.txs[r.Intn(len(g.txs))]
			if len(ex) >= 3 && r.Intn(4) == 0 { // an exon-skipping read
				k := 1 + r.Intn(len(ex)-2)
				ex = append(slices.Clone(ex[:k]), ex[k+1:]...)
			}
			tlen := 0
			for _, e := range ex {
				tlen += e.end - e.start
			}
			n := 5 + r.Intn(60)
			off := r.Intn(max(1, tlen-n))
			pos, cig := readFrom(r, ex, off, min(n, tlen))
			switch r.Intn(6) {
			case 0: // shifted off the exon structure
				pos += r.Intn(21) - 10
			case 1:
				cig = randomCigar(r)
			}
			return max(0, pos) + 1, cig
		}
		var recs []*htsio.SamRecord
		for i := 0; i < 50; i++ {
			name := fmt.Sprintf("q%d", i)
			p1, c1 := sample()
			if r.Intn(2) == 0 {
				recs = append(recs, &htsio.SamRecord{ReadName: name, Flag: 0x10 * r.Intn(2), RefName: "chr1", Pos: p1, MapQ: 60, Cigar: c1, RefNext: "*"})
				continue
			}
			p2, c2 := sample()
			if p2 < p1 {
				p1, c1, p2, c2 = p2, c2, p1, c1
			}
			f1, f2 := 0x1|0x2|0x40|0x20, 0x1|0x2|0x80|0x10
			if r.Intn(2) == 0 {
				f1, f2 = 0x1|0x2|0x80|0x20, 0x1|0x2|0x40|0x10 // read 2 first
			}
			q2 := 60
			if r.Intn(5) == 0 {
				q2 = 0 // filtered: the first mate waits for nothing
			}
			recs = append(recs,
				&htsio.SamRecord{ReadName: name, Flag: f1, RefName: "chr1", Pos: p1, MapQ: 60, Cigar: c1, RefNext: "=", PosNext: p2},
				&htsio.SamRecord{ReadName: name, Flag: f2, RefName: "chr1", Pos: p2, MapQ: q2, Cigar: c2, RefNext: "=", PosNext: p1})
		}
		slices.SortStableFunc(recs, func(a, b *htsio.SamRecord) int { return a.Pos - b.Pos })

		var all []*countFeature
		all = append(all, txFeats...)
		for _, g := range genes {
			all = append(all, g.feat)
		}
		sorted := slices.Clone(all)
		slices.SortStableFunc(sorted, func(a, b *countFeature) int { return a.start - b.start })
		orient := []string{libUnstranded, libFR, libRF}[r.Intn(3)]
		pass := func(rec *htsio.SamRecord) bool { return rec.MapQ > 0 }
		e := &countEngine{orient: orient, pass: pass, byRef: map[string][]*countFeature{"chr1": sorted}}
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

		// Brute force, by fragment.
		frags := map[string][]*htsio.SamRecord{}
		var order []string
		for _, rec := range recs {
			if !pass(rec) {
				continue
			}
			if frags[rec.ReadName] == nil {
				order = append(order, rec.ReadName)
			}
			frags[rec.ReadName] = append(frags[rec.ReadName], rec)
		}
		strandOK := func(rec *htsio.SamRecord, s bed.Strand) bool {
			if orient == libUnstranded {
				return true
			}
			onPlus := rec.Flag&0x10 == 0
			if rec.Flag&0x80 != 0 {
				onPlus = !onPlus
			}
			if orient == libRF {
				onPlus = !onPlus
			}
			return onPlus == (s == bed.StrandPlus)
		}
		fits := func(f *countFeature, ex []countBlock, rs []*htsio.SamRecord) bool {
			for _, rec := range rs {
				if !strandOK(rec, f.strand) || !bruteCompatible(ex, rec) {
					return false
				}
			}
			return true
		}
		wantCount := map[*countFeature]int64{}
		wantUnique := map[*countFeature]int64{}
		wantIncompat := map[*countFeature]int64{}
		for _, name := range order {
			rs := frags[name]
			var compat []*countFeature
			for _, tf := range txFeats {
				if fits(tf, tf.blocks, rs) {
					compat = append(compat, tf)
				}
			}
			for _, tf := range compat {
				wantCount[tf]++
				if len(compat) == 1 {
					wantUnique[tf]++
				}
			}
			for _, g := range genes {
				hit := false
				for _, rec := range rs {
					if !strandOK(rec, g.strand) {
						continue
					}
					for _, b := range alignedBlocks(rec) {
						for _, fb := range g.feat.blocks {
							if b.start < fb.end && fb.start < b.end {
								hit = true
							}
						}
					}
				}
				if !hit {
					continue
				}
				wantCount[g.feat]++
				any := false
				for _, ex := range g.txs {
					if fits(g.feat, ex, rs) {
						any = true
					}
				}
				if !any {
					wantIncompat[g.feat]++
				}
			}
		}
		if e.total != int64(len(order)) {
			t.Fatalf("seed %d: total %d, want %d fragments", seed, e.total, len(order))
		}
		for i, f := range all {
			if f.count != wantCount[f] || f.unique != wantUnique[f] || f.incompatible != wantIncompat[f] {
				t.Fatalf("seed %d (%s): feature %d %v: count/unique/incompatible %d/%d/%d, brute force %d/%d/%d",
					seed, orient, i, f.blocks, f.count, f.unique, f.incompatible, wantCount[f], wantUnique[f], wantIncompat[f])
			}
		}
	}
}
