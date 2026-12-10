package gtcheck

import (
	"fmt"
	"math"
	"math/rand/v2"
	"testing"
)

func TestObserve(t *testing.T) {
	p := DefaultParams()
	cases := []struct {
		c    Counts
		want Obs
	}{
		{Counts{0, 0}, ObsNone},
		{Counts{2, 1}, ObsNone},      // below MinDepth
		{Counts{20, 0}, ObsRef},      //
		{Counts{20, 1}, ObsRef},      // 1/21 < 10%: error
		{Counts{0, 20}, ObsAlt},      //
		{Counts{10, 10}, ObsBoth},    //
		{Counts{18, 2}, ObsBoth},     // exactly 10% and 2 reads
		{Counts{3, 1}, ObsAmbiguous}, // 25% but one read
		{Counts{30, 3}, ObsRef},      // 9% < floor
		{Counts{2, 30}, ObsAlt},      // 6% < floor
		{Counts{100, 10}, ObsRef},    // 9.1% < floor
		{Counts{90, 10}, ObsBoth},    // 10%
	}
	for _, tc := range cases {
		if got := p.Observe(tc.c); got != tc.want {
			t.Errorf("Observe(%+v) = %v, want %v", tc.c, got, tc.want)
		}
	}
}

func TestCompareTable(t *testing.T) {
	want := map[Obs][3]Outcome{
		ObsBoth:      {Mismatch, Match, Mismatch},
		ObsRef:       {Match, Neutral, Mismatch},
		ObsAlt:       {Mismatch, Neutral, Match},
		ObsAmbiguous: {Skip, Skip, Skip},
		ObsNone:      {Skip, Skip, Skip},
	}
	for o, row := range want {
		for g := HomRef; g <= HomAlt; g++ {
			if got := Compare(o, g); got != row[g] {
				t.Errorf("Compare(%v, %d) = %d, want %d", o, g, got, row[g])
			}
		}
		if got := Compare(o, Missing); got != Skip {
			t.Errorf("Compare(%v, Missing) = %d, want Skip", o, got)
		}
	}
}

// TestLikelihoodOrdering checks that each genotype is the most likely one for
// the reads it would produce, and that one-allele reads at a het cost little.
func TestLikelihoodOrdering(t *testing.T) {
	p := DefaultParams()
	best := func(c Counts) Genotype {
		g := HomRef
		for h := Het; h <= HomAlt; h++ {
			if p.LogLik(h, c) > p.LogLik(g, c) {
				g = h
			}
		}
		return g
	}
	if g := best(Counts{30, 0}); g != HomRef {
		t.Errorf("30 ref reads: best %d", g)
	}
	if g := best(Counts{15, 15}); g != Het {
		t.Errorf("15/15: best %d", g)
	}
	if g := best(Counts{0, 30}); g != HomAlt {
		t.Errorf("30 alt reads: best %d", g)
	}
	// 30 ref reads at a het: the monoallelic term keeps the penalty near
	// log10(m/2) (about -1.1) rather than 30*log10(0.5) (about -9).
	het := p.LogLik(Het, Counts{30, 0}) - p.LogLik(HomRef, Counts{30, 0})
	if het < -1.5 || het > -0.9 {
		t.Errorf("het vs hom-ref on 30 ref reads: %.2f, want about -1.1", het)
	}
	// Opposite homozygote is penalized, but one site can cost no more than
	// the outlier term allows: about log10(0.01) + log10(1/31).
	if d := p.LogLik(HomAlt, Counts{30, 0}) - p.LogLik(HomRef, Counts{30, 0}); d > -3 || d < -4 {
		t.Errorf("hom-alt vs hom-ref on 30 ref reads: %.2f, want about -3.4", d)
	}
	// Without the outlier term, it is the full binomial penalty.
	p.OutlierRate = 0
	if d := p.LogLik(HomAlt, Counts{30, 0}) - p.LogLik(HomRef, Counts{30, 0}); d > -50 {
		t.Errorf("hom-alt vs hom-ref, no outliers: %.1f, want < -50", d)
	}
	// With MonoRate 0, het is pure binomial(0.5).
	p.MonoRate = 0
	if got, want := p.LogLik(Het, Counts{3, 2}), 5*math.Log10(0.5); math.Abs(got-want) > 1e-12 {
		t.Errorf("het, m=0: %g want %g", got, want)
	}
}

func TestNullIsMixture(t *testing.T) {
	p := DefaultParams()
	c := Counts{12, 7}
	af := 0.3
	want := math.Log10(0.49*math.Pow(10, p.LogLik(HomRef, c)) +
		0.42*math.Pow(10, p.LogLik(Het, c)) +
		0.09*math.Pow(10, p.LogLik(HomAlt, c)))
	if got := p.NullLogLik(c, af); math.Abs(got-want) > 1e-9 {
		t.Errorf("NullLogLik = %g, want %g", got, want)
	}
}

func TestValidate(t *testing.T) {
	if err := DefaultParams().Validate(); err != nil {
		t.Fatalf("defaults invalid: %v", err)
	}
	bad := DefaultParams()
	bad.MinAlleleFrac = 0.5
	bad.ErrorRate = 0
	if err := bad.Validate(); err == nil {
		t.Error("want error for MinAlleleFrac 0.5 and ErrorRate 0")
	}
	if _, err := NewMatrix(DefaultParams(), []string{"a", "a"}, []string{"x"}); err == nil {
		t.Error("want error for duplicate observed names")
	}
}

// cohort simulates genotypes at nSites biallelic SNVs for nInd individuals.
type cohort struct {
	af  []float64
	gts [][]Genotype // [site][individual]
}

func simCohort(r *rand.Rand, nInd, nSites int) cohort {
	c := cohort{af: make([]float64, nSites), gts: make([][]Genotype, nSites)}
	for s := range nSites {
		af := 0.05 + 0.9*r.Float64()
		row := make([]Genotype, nInd)
		for i := range row {
			var g Genotype
			if r.Float64() < af {
				g++
			}
			if r.Float64() < af {
				g++
			}
			row[i] = g
		}
		// Panel AF as the command computes it: from the cohort's own calls.
		var alt int
		for _, g := range row {
			alt += int(g)
		}
		c.af[s] = float64(alt) / float64(2*nInd)
		c.gts[s] = row
	}
	return c
}

// simReads draws RNA reads at one site for a library made of the given
// individuals in the given proportions. Expression is patchy (most sites get
// no reads), hets are monoallelic 15% of the time and otherwise imbalanced,
// and reads carry 0.5% error.
func simReads(r *rand.Rand, gts []Genotype, from []int, mix []float64) Counts {
	if r.Float64() < 0.5 {
		return Counts{}
	}
	depth := 1 + r.IntN(40)
	// Allele fraction per contributor, fixed for the site.
	fracs := make([]float64, len(from))
	for k, ind := range from {
		switch gts[ind] {
		case HomRef:
			fracs[k] = 0
		case HomAlt:
			fracs[k] = 1
		case Het:
			switch u := r.Float64(); {
			case u < 0.075:
				fracs[k] = 0
			case u < 0.15:
				fracs[k] = 1
			default:
				fracs[k] = 0.3 + 0.4*r.Float64()
			}
		}
	}
	var c Counts
	for range depth {
		k := 0
		for u := r.Float64(); k < len(mix)-1 && u > mix[k]; k++ {
			u -= mix[k]
		}
		alt := r.Float64() < fracs[k]
		if r.Float64() < 0.005 {
			alt = !alt
		}
		if alt {
			c.Alt++
		} else {
			c.Ref++
		}
	}
	return c
}

func names(prefix string, n int) []string {
	out := make([]string, n)
	for i := range out {
		out[i] = fmt.Sprintf("%s%02d", prefix, i)
	}
	return out
}

// TestSimulatedCohort runs the whole check on a simulated cohort: correct
// libraries pass, a swapped label is caught, a duplicated library is not
// mutual, a mixture shows minor-allele reads at homozygous sites, and a person
// outside the cohort matches nobody.
func TestSimulatedCohort(t *testing.T) {
	r := rand.New(rand.NewPCG(1, 2))
	const nInd, nSites = 60, 3000
	co := simCohort(r, nInd, nSites)
	cands := names("S", nInd)

	type lib struct {
		name string
		from []int
		mix  []float64
	}
	var libs []lib
	for i := range 10 {
		libs = append(libs, lib{cands[i], []int{i}, []float64{1}})
	}
	// S10's label is on S11's library.
	libs = append(libs, lib{"S10", []int{11}, []float64{1}})
	// A second library of S03 under the name S12.
	libs = append(libs, lib{"S12", []int{3}, []float64{1}})
	// S13 contaminated 50/50 with S14.
	libs = append(libs, lib{"S13", []int{13, 14}, []float64{0.5, 0.5}})
	// Someone not in the cohort: index nInd is simulated below.
	libs = append(libs, lib{"X00", []int{nInd}, []float64{1}})

	// Genotypes for the outsider, drawn from the same frequencies.
	outsider := make([]Genotype, nSites)
	for s := range nSites {
		for range 2 {
			if r.Float64() < co.af[s] {
				outsider[s]++
			}
		}
	}

	obsNames := make([]string, len(libs))
	for i, l := range libs {
		obsNames[i] = l.name
	}
	m, err := NewMatrix(DefaultParams(), obsNames, cands)
	if err != nil {
		t.Fatal(err)
	}
	counts := make([]Counts, len(libs))
	for s := range nSites {
		all := append(co.gts[s][:nInd:nInd], outsider[s])
		for i, l := range libs {
			counts[i] = simReads(r, all, l.from, l.mix)
		}
		// S01's library carries 40 artifact sites (editing, mismapping): all
		// alt reads where S01 is hom-ref. It must still pass.
		if s < 400 && co.gts[s][1] == HomRef && s%4 == 0 {
			counts[1] = Counts{Ref: 0, Alt: 25}
		}
		if err := m.AddSite(co.gts[s], co.af[s], counts, nil); err != nil {
			t.Fatal(err)
		}
	}

	expected := map[string]string{}
	for _, n := range obsNames {
		expected[n] = n // same-name convention; X00 is not a candidate
	}
	calls := m.Calls(expected, DefaultThresholds())
	byName := map[string]Call{}
	for _, c := range calls {
		byName[c.Sample] = c
		best := "-"
		if c.Best >= 0 {
			best = cands[c.Best]
		}
		bs := m.Score(indexOf(obsNames, c.Sample), c.Best)
		t.Logf("%s: best=%s lod=%.1f conc=%.3f inf=%d margin=%.1f homminor=%.3f status=%s",
			c.Sample, best, bs.LOD(), bs.Concordance(), bs.Informative(), c.Margin, bs.HomMinorFrac(), c.Status)
	}

	for i := range 10 {
		c := byName[cands[i]]
		if i == 3 {
			continue // S03 has a duplicate library; checked below
		}
		if c.Status != Pass || cands[c.Best] != cands[i] {
			t.Errorf("%s: status %s best %s, want PASS as itself", cands[i], c.Status, cands[c.Best])
		}
	}
	if c := byName["S10"]; c.Status != Swap || cands[c.Best] != "S11" {
		t.Errorf("S10 (S11's library): status %s best %s, want MISMATCH best S11", c.Status, cands[c.Best])
	}
	// S03 and S12 are the same person: whichever S03 ranks second is not
	// mutual; S12 is also a swap (best S03, expected S12).
	s03, s12 := byName["S03"], byName["S12"]
	if cands[s03.Best] != "S03" || cands[s12.Best] != "S03" {
		t.Errorf("duplicate library: S03 best %s, S12 best %s; want both S03", cands[s03.Best], cands[s12.Best])
	}
	if s03.Status != Pass && s03.Status != NotMutual {
		t.Errorf("S03 status %s, want PASS or NOT_MUTUAL", s03.Status)
	}
	if s12.Status != Swap {
		t.Errorf("S12 status %s, want MISMATCH", s12.Status)
	}
	// The mixture: minor-allele reads at hom sites far above the clean libraries.
	mi := indexOf(obsNames, "S13")
	mix := m.Score(mi, byName["S13"].Best).HomMinorFrac()
	clean := m.Score(0, 0).HomMinorFrac()
	if !(mix > 0.1 && clean < 0.03) {
		t.Errorf("hom minor fraction: mixture %.3f, clean %.3f; want > 0.1 and < 0.03", mix, clean)
	}
	if byName["S13"].Status == Pass {
		t.Errorf("mixture passed")
	}
	if c := byName["X00"]; c.Status != NoMatch {
		t.Errorf("outsider status %s, want NO_MATCH", c.Status)
	}
}

func TestLowSites(t *testing.T) {
	m, _ := NewMatrix(DefaultParams(), []string{"a"}, []string{"a", "b"})
	_ = m.AddSite([]Genotype{HomRef, HomAlt}, 0.5, []Counts{{20, 0}}, nil)
	c := m.Calls(map[string]string{"a": "a"}, DefaultThresholds())[0]
	if c.Status != LowSites {
		t.Errorf("status %s, want LOW_SITES", c.Status)
	}
	if c.UsableSites != 1 {
		t.Errorf("usable sites %d, want 1", c.UsableSites)
	}
}

func TestRankingIgnoresInputOrder(t *testing.T) {
	// Two candidates with identical genotypes tie on every score; the name
	// decides, whichever order they arrive in.
	for _, cands := range [][]string{{"b", "a"}, {"a", "b"}} {
		m, _ := NewMatrix(DefaultParams(), []string{"x"}, cands)
		for range 100 {
			_ = m.AddSite([]Genotype{Het, Het}, 0.5, []Counts{{10, 10}}, nil)
		}
		c := m.Calls(nil, DefaultThresholds())[0]
		if cands[c.Best] != "a" {
			t.Errorf("candidates %v: best %s, want a", cands, cands[c.Best])
		}
		if c.Status != Ambiguous {
			t.Errorf("identical candidates: status %s, want AMBIGUOUS", c.Status)
		}
	}
}

func indexOf(xs []string, x string) int {
	for i, v := range xs {
		if v == x {
			return i
		}
	}
	return -1
}
