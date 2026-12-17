// Package gtcheck scores sequencing reads against known genotypes to confirm a
// sample's identity, for the vcf-gtcheck command.
//
// The input for one comparison is, at each site of a panel of biallelic SNVs,
// the reference and alternate read counts observed in one sequenced sample
// (typically RNA-seq) and the genotype of one candidate individual. Every
// observed sample is scored against every candidate (all-vs-all), so the
// answer to "is this library who we think it is?" is a ranking, not a single
// concordance figure: the expected individual must be the best candidate, by a
// clear margin over the next best, and the best candidate's own best library
// must be this one.
//
// Two scores are kept for each pair:
//
//   - Concordance, from a per-site classification of what the reads show
//     against the candidate's genotype ([Compare]). A heterozygous candidate
//     whose reads show only one allele is neutral rather than a mismatch,
//     because RNA routinely shows one allele at a heterozygous site
//     (allele-specific or monoallelic expression, imprinting, NMD).
//   - LOD, the log10 likelihood ratio of the reads given the candidate's
//     genotypes against the reads given a random person drawn from the panel's
//     allele frequencies under Hardy-Weinberg equilibrium. The heterozygous
//     likelihood is a mixture that allows monoallelic expression, which is the
//     same "do not penalize" rule written as a probability. LODs are comparable
//     across cohorts where a concordance threshold is not, and the difference
//     between two candidates' LODs is the log10 likelihood ratio between them.
//
// The package has no I/O; the command reads the genotype VCF and the
// sam-vcfcount tables and feeds them in.
package gtcheck

import (
	"cmp"
	"errors"
	"fmt"
	"math"
	"slices"
)

// Genotype is a biallelic genotype as an alternate-allele dosage.
type Genotype int8

// Genotype values. Missing is a no-call, which is skipped wherever it appears.
const (
	Missing Genotype = -1
	HomRef  Genotype = 0
	Het     Genotype = 1
	HomAlt  Genotype = 2
)

// Counts holds the reads observed carrying each allele at one site.
type Counts struct {
	Ref, Alt int
}

// Depth is the number of reads carrying either allele.
func (c Counts) Depth() int { return c.Ref + c.Alt }

// Obs is what the reads at one site show, independent of any candidate.
type Obs int8

const (
	// ObsNone means too few reads to say anything (depth below MinDepth).
	ObsNone Obs = iota
	// ObsAmbiguous means the minor allele is present above the noise floor
	// but without enough reads to call both alleles. It is skipped for
	// concordance; the likelihood still uses the reads.
	ObsAmbiguous
	// ObsRef means only the reference allele, above the noise floor.
	ObsRef
	// ObsAlt means only the alternate allele, above the noise floor.
	ObsAlt
	// ObsBoth means both alleles, each with enough reads and fraction.
	ObsBoth
)

func (o Obs) String() string {
	switch o {
	case ObsNone:
		return "none"
	case ObsAmbiguous:
		return "ambiguous"
	case ObsRef:
		return "ref"
	case ObsAlt:
		return "alt"
	case ObsBoth:
		return "both"
	}
	return fmt.Sprintf("Obs(%d)", int8(o))
}

// Outcome is the concordance class of one site for one candidate.
type Outcome int8

const (
	// Skip means the site says nothing about this candidate: no call, too few
	// reads, or an ambiguous observation.
	Skip Outcome = iota
	// Match means the reads agree with the candidate's genotype.
	Match
	// Mismatch means the reads contradict the candidate's genotype.
	Mismatch
	// Neutral is a heterozygous candidate whose reads show one allele: allowed
	// in RNA, so neither a match nor a mismatch.
	Neutral
)

// Compare classifies an observation against a candidate's genotype:
//
//	reads show     candidate          outcome
//	both alleles   het                match
//	both alleles   hom-ref, hom-alt   mismatch
//	one allele     same homozygote    match
//	one allele     other homozygote   mismatch
//	one allele     het                neutral
func Compare(o Obs, g Genotype) Outcome {
	if g == Missing {
		return Skip
	}
	switch o {
	case ObsBoth:
		if g == Het {
			return Match
		}
		return Mismatch
	case ObsRef, ObsAlt:
		if g == Het {
			return Neutral
		}
		if (o == ObsRef) == (g == HomRef) {
			return Match
		}
		return Mismatch
	}
	return Skip
}

// Params are the thresholds and model rates. Use [DefaultParams] and change
// what is needed; the zero value is not valid.
type Params struct {
	// MinDepth is the fewest ref+alt reads for a site to count at all.
	MinDepth int
	// MinAlleleReads is the fewest reads that make an allele present when
	// calling both alleles.
	MinAlleleReads int
	// MinAlleleFrac is the noise floor: an allele below this fraction of the
	// reads is treated as error, and both alleles must reach it to be called
	// present. Must be in (0, 0.5).
	MinAlleleFrac float64
	// ErrorRate is the per-read probability of observing the other allele at
	// a homozygous site (sequencing and alignment error). Must be in (0, 0.5).
	ErrorRate float64
	// MonoRate is the probability that a heterozygous site expresses a single
	// allele (allele-specific or monoallelic expression). Must be in [0, 1).
	MonoRate float64
	// OutlierRate is the probability that a site's reads say nothing about
	// the genotype at all -- an unfiltered RNA editing site, a mismapped
	// paralog, a genotyping error -- and its allele fraction is anything. It
	// caps what one site can cost: without it, 20 alt reads at a true hom-ref
	// site cost the right person about 40 LOD, enough for a few such sites to
	// sink a correct match. Must be in [0, 1).
	OutlierRate float64
}

// DefaultParams returns the defaults: depth 4, 2 reads and 10% for an allele,
// 1% error, 15% monoallelic expression, 1% outlier sites.
func DefaultParams() Params {
	return Params{
		MinDepth:       4,
		MinAlleleReads: 2,
		MinAlleleFrac:  0.1,
		ErrorRate:      0.01,
		MonoRate:       0.15,
		OutlierRate:    0.01,
	}
}

// Validate reports a parameter outside its range.
func (p Params) Validate() error {
	var errs []error
	if p.MinDepth < 1 {
		errs = append(errs, fmt.Errorf("min depth must be >= 1 (got %d)", p.MinDepth))
	}
	if p.MinAlleleReads < 1 {
		errs = append(errs, fmt.Errorf("min allele reads must be >= 1 (got %d)", p.MinAlleleReads))
	}
	if !(p.MinAlleleFrac > 0 && p.MinAlleleFrac < 0.5) {
		errs = append(errs, fmt.Errorf("min allele fraction must be in (0, 0.5) (got %g)", p.MinAlleleFrac))
	}
	if !(p.ErrorRate > 0 && p.ErrorRate < 0.5) {
		errs = append(errs, fmt.Errorf("error rate must be in (0, 0.5) (got %g)", p.ErrorRate))
	}
	if !(p.MonoRate >= 0 && p.MonoRate < 1) {
		errs = append(errs, fmt.Errorf("monoallelic rate must be in [0, 1) (got %g)", p.MonoRate))
	}
	if !(p.OutlierRate >= 0 && p.OutlierRate < 1) {
		errs = append(errs, fmt.Errorf("outlier rate must be in [0, 1) (got %g)", p.OutlierRate))
	}
	return errors.Join(errs...)
}

// Observe classifies the reads at one site.
func (p Params) Observe(c Counts) Obs {
	d := c.Depth()
	if d < p.MinDepth || d == 0 {
		return ObsNone
	}
	refFrac := float64(c.Ref) / float64(d)
	altFrac := float64(c.Alt) / float64(d)
	hasRef := c.Ref >= p.MinAlleleReads && refFrac >= p.MinAlleleFrac
	hasAlt := c.Alt >= p.MinAlleleReads && altFrac >= p.MinAlleleFrac
	switch {
	case hasRef && hasAlt:
		return ObsBoth
	case altFrac < p.MinAlleleFrac:
		return ObsRef
	case refFrac < p.MinAlleleFrac:
		return ObsAlt
	}
	return ObsAmbiguous
}

// LogLik returns log10 P(reads | genotype), without the binomial coefficient,
// which is the same for every genotype at a site and cancels in every ratio
// this package forms. With probability OutlierRate the site is an outlier
// whose allele fraction is uniform on [0, 1]. A Missing genotype returns 0.
func (p Params) LogLik(g Genotype, c Counts) float64 {
	if g == Missing {
		return 0
	}
	model := p.modelLogLik(g, c)
	if p.OutlierRate == 0 {
		return model
	}
	return log10SumExp(math.Log10(1-p.OutlierRate)+model, math.Log10(p.OutlierRate)+uniformLog10(c))
}

// uniformLog10 is log10 of the integral of q^alt (1-q)^ref over q in [0, 1],
// the Beta function B(alt+1, ref+1).
func uniformLog10(c Counts) float64 {
	la, _ := math.Lgamma(float64(c.Alt) + 1)
	lr, _ := math.Lgamma(float64(c.Ref) + 1)
	ln, _ := math.Lgamma(float64(c.Alt+c.Ref) + 2)
	return (la + lr - ln) / math.Ln10
}

func (p Params) modelLogLik(g Genotype, c Counts) float64 {
	e := p.ErrorRate
	switch g {
	case HomRef:
		return binomLog10(c, e)
	case HomAlt:
		return binomLog10(c, 1-e)
	case Het:
		m := p.MonoRate
		terms := []float64{math.Log10(1-m) + binomLog10(c, 0.5)}
		if m > 0 {
			half := math.Log10(m / 2)
			terms = append(terms, half+binomLog10(c, e), half+binomLog10(c, 1-e))
		}
		return log10SumExp(terms...)
	}
	return 0
}

// NullLogLik returns log10 P(reads | a random person), the genotype
// likelihoods weighted by Hardy-Weinberg frequencies at alternate allele
// frequency af. af is clamped to [1e-3, 1-1e-3] so a site that is monomorphic
// in a small cohort does not make the null impossible.
func (p Params) NullLogLik(c Counts, af float64) float64 {
	af = min(max(af, 1e-3), 1-1e-3)
	q := 1 - af
	return log10SumExp(
		2*math.Log10(q)+p.LogLik(HomRef, c),
		math.Log10(2*af*q)+p.LogLik(Het, c),
		2*math.Log10(af)+p.LogLik(HomAlt, c),
	)
}

// binomLog10 is log10(q^alt * (1-q)^ref): reads independently alt with
// probability q.
func binomLog10(c Counts, q float64) float64 {
	return float64(c.Alt)*math.Log10(q) + float64(c.Ref)*math.Log10(1-q)
}

func log10SumExp(xs ...float64) float64 {
	m := math.Inf(-1)
	for _, x := range xs {
		m = max(m, x)
	}
	if math.IsInf(m, -1) {
		return m
	}
	var s float64
	for _, x := range xs {
		s += math.Pow(10, x-m)
	}
	return m + math.Log10(s)
}

// Site is one sample's reads at one site, evaluated once for every genotype so
// that scoring it against many candidates is a lookup per candidate.
type Site struct {
	Counts Counts
	Obs    Obs
	ll     [3]float64
	null   float64
}

// Evaluate prepares one sample's reads at a site with alternate allele
// frequency af. Its Usable method reports whether the site counts at all.
func (p Params) Evaluate(c Counts, af float64) Site {
	s := Site{Counts: c, Obs: p.Observe(c)}
	if s.Obs == ObsNone {
		return s
	}
	for g := HomRef; g <= HomAlt; g++ {
		s.ll[g] = p.LogLik(g, c)
	}
	s.null = p.NullLogLik(c, af)
	return s
}

// Usable reports whether the site has enough reads to be scored.
func (s Site) Usable() bool { return s.Obs != ObsNone }

// Score accumulates one observed sample against one candidate.
type Score struct {
	// Sites is every site scored: enough reads and a called genotype.
	Sites int
	// Matches, Mismatches and Neutral count the concordance outcomes; Sites
	// minus all three is the ambiguous observations.
	Matches, Mismatches, Neutral int
	// LogLik and NullLogLik are the summed log10 likelihoods under the
	// candidate's genotypes and under a random person.
	LogLik, NullLogLik float64
	// HomReads is every read at sites where the candidate is homozygous, and
	// HomMinor those carrying the other allele: error, or another person's
	// DNA in the library.
	HomReads, HomMinor int
}

// Add scores one site against the candidate's genotype g.
func (s *Score) Add(site Site, g Genotype) {
	if g == Missing || !site.Usable() {
		return
	}
	s.Sites++
	switch Compare(site.Obs, g) {
	case Match:
		s.Matches++
	case Mismatch:
		s.Mismatches++
	case Neutral:
		s.Neutral++
	}
	s.LogLik += site.ll[g]
	s.NullLogLik += site.null
	switch g {
	case HomRef:
		s.HomReads += site.Counts.Depth()
		s.HomMinor += site.Counts.Alt
	case HomAlt:
		s.HomReads += site.Counts.Depth()
		s.HomMinor += site.Counts.Ref
	}
}

// Informative is the number of sites that were a match or a mismatch.
func (s Score) Informative() int { return s.Matches + s.Mismatches }

// Concordance is matches over informative sites, NaN when there are none.
func (s Score) Concordance() float64 {
	if s.Informative() == 0 {
		return math.NaN()
	}
	return float64(s.Matches) / float64(s.Informative())
}

// LOD is log10 P(reads | candidate) / P(reads | random person).
func (s Score) LOD() float64 { return s.LogLik - s.NullLogLik }

// HomMinorFrac is the fraction of reads at the candidate's homozygous sites
// that carry the other allele, NaN with no such reads. For the right person it
// sits near the error rate; a mixed or contaminated library raises it.
func (s Score) HomMinorFrac() float64 {
	if s.HomReads == 0 {
		return math.NaN()
	}
	return float64(s.HomMinor) / float64(s.HomReads)
}

// Matrix scores every observed sample against every candidate.
type Matrix struct {
	Params     Params
	Observed   []string
	Candidates []string
	scores     [][]Score
	sites      []int
}

// NewMatrix makes an empty matrix. Names must be unique within each list.
func NewMatrix(p Params, observed, candidates []string) (*Matrix, error) {
	if err := p.Validate(); err != nil {
		return nil, err
	}
	for _, names := range [][]string{observed, candidates} {
		seen := map[string]bool{}
		for _, n := range names {
			if seen[n] {
				return nil, fmt.Errorf("duplicate sample name %q", n)
			}
			seen[n] = true
		}
	}
	m := &Matrix{
		Params:     p,
		Observed:   slices.Clone(observed),
		Candidates: slices.Clone(candidates),
		scores:     make([][]Score, len(observed)),
		sites:      make([]int, len(observed)),
	}
	for i := range m.scores {
		m.scores[i] = make([]Score, len(candidates))
	}
	return m, nil
}

// AddSite scores one site: gts holds every candidate's genotype (in Candidates
// order), af the site's alternate allele frequency, and counts every observed
// sample's reads (in Observed order), with has[i] false where sample i has no
// count row for the site. A nil has means every sample has one.
func (m *Matrix) AddSite(gts []Genotype, af float64, counts []Counts, has []bool) error {
	if len(gts) != len(m.Candidates) {
		return fmt.Errorf("got %d genotypes for %d candidates", len(gts), len(m.Candidates))
	}
	if len(counts) != len(m.Observed) || (has != nil && len(has) != len(m.Observed)) {
		return fmt.Errorf("got %d counts for %d observed samples", len(counts), len(m.Observed))
	}
	for i, c := range counts {
		if has != nil && !has[i] {
			continue
		}
		site := m.Params.Evaluate(c, af)
		if !site.Usable() {
			continue
		}
		m.sites[i]++
		row := m.scores[i]
		for j, g := range gts {
			row[j].Add(site, g)
		}
	}
	return nil
}

// Score returns observed sample i against candidate j.
func (m *Matrix) Score(i, j int) Score { return m.scores[i][j] }

// UsableSites is the number of sites with enough reads in observed sample i,
// whatever the candidates' genotypes.
func (m *Matrix) UsableSites(i int) int { return m.sites[i] }

// Status is the identity verdict for one observed sample.
type Status string

// Statuses, in the order they are tested: the first that applies is reported.
const (
	// LowSites: the best candidate has fewer informative sites than
	// Thresholds.MinSites, so nothing else can be judged.
	LowSites Status = "LOW_SITES"
	// NoMatch: no candidate beats a random person by Thresholds.MinLOD; the
	// individual is probably not among the candidates.
	NoMatch Status = "NO_MATCH"
	// Swap: the best candidate is not the expected individual.
	Swap Status = "MISMATCH"
	// Ambiguous: the best candidate does not beat the second by
	// Thresholds.MinMargin -- a relative, a mixture, or too little data.
	Ambiguous Status = "AMBIGUOUS"
	// NotMutual: the best candidate's own best library is another sample, as
	// when two libraries are the same person.
	NotMutual Status = "NOT_MUTUAL"
	// Pass: none of the above.
	Pass Status = "PASS"
)

// Thresholds decide the status of each call.
type Thresholds struct {
	MinSites  int     // informative sites the best candidate needs
	MinLOD    float64 // LOD the best candidate needs over a random person
	MinMargin float64 // LOD the best candidate needs over the second
}

// DefaultThresholds are 50 informative sites, LOD 5 and a margin of 5: the
// best candidate is 10^5 times better supported than a random person and than
// the runner-up.
func DefaultThresholds() Thresholds {
	return Thresholds{MinSites: 50, MinLOD: 5, MinMargin: 5}
}

// Call is the identity verdict for one observed sample.
type Call struct {
	Sample string
	// Expected is the candidate this sample should be, "" when not known.
	Expected string
	// UsableSites has enough reads, whatever the candidate.
	UsableSites int
	// Best and Second are candidate indexes by LOD, -1 when absent.
	Best, Second int
	// ExpectedIdx is the expected candidate's index, -1 when not known.
	ExpectedIdx int
	// Margin is Best's LOD minus Second's (+Inf with one candidate).
	Margin float64
	// Reverse is the observed sample that Best scores highest against.
	Reverse int
	Status  Status
}

// Calls ranks the candidates for every observed sample and assigns a status.
// expected maps an observed sample to the candidate it should be; a sample
// missing from it, or mapped to a name that is not a candidate, has no
// expectation and cannot be a swap.
func (m *Matrix) Calls(expected map[string]string, t Thresholds) []Call {
	candIdx := make(map[string]int, len(m.Candidates))
	for j, n := range m.Candidates {
		candIdx[n] = j
	}

	// The best observed sample for each candidate, for the reverse check.
	reverse := make([]int, len(m.Candidates))
	for j := range m.Candidates {
		reverse[j] = -1
		for i := range m.Observed {
			if reverse[j] < 0 || better(m.scores[i][j], m.scores[reverse[j]][j], m.Observed[i], m.Observed[reverse[j]]) {
				reverse[j] = i
			}
		}
	}

	calls := make([]Call, len(m.Observed))
	for i, name := range m.Observed {
		row := m.scores[i]
		order := make([]int, len(m.Candidates))
		for j := range order {
			order[j] = j
		}
		slices.SortFunc(order, func(a, b int) int {
			if better(row[a], row[b], m.Candidates[a], m.Candidates[b]) {
				return -1
			}
			if better(row[b], row[a], m.Candidates[b], m.Candidates[a]) {
				return 1
			}
			return 0
		})

		c := Call{Sample: name, UsableSites: m.sites[i], Best: -1, Second: -1, ExpectedIdx: -1, Reverse: -1, Margin: math.Inf(1)}
		if e, ok := expected[name]; ok {
			if j, ok := candIdx[e]; ok {
				c.Expected, c.ExpectedIdx = e, j
			}
		}
		if len(order) > 0 {
			c.Best = order[0]
			c.Reverse = reverse[c.Best]
		}
		if len(order) > 1 {
			c.Second = order[1]
			c.Margin = row[c.Best].LOD() - row[c.Second].LOD()
		}
		c.Status = status(c, row, i, t)
		calls[i] = c
	}
	return calls
}

func status(c Call, row []Score, i int, t Thresholds) Status {
	if c.Best < 0 || row[c.Best].Informative() < t.MinSites {
		return LowSites
	}
	if row[c.Best].LOD() < t.MinLOD {
		return NoMatch
	}
	if c.ExpectedIdx >= 0 && c.ExpectedIdx != c.Best {
		return Swap
	}
	if c.Margin < t.MinMargin {
		return Ambiguous
	}
	if c.Reverse != i {
		return NotMutual
	}
	return Pass
}

// better orders by LOD, then concordance, then name, so a ranking depends
// only on the scores and never on input order.
func better(a, b Score, aName, bName string) bool {
	if a.LOD() != b.LOD() {
		return a.LOD() > b.LOD()
	}
	ca, cb := a.Concordance(), b.Concordance()
	if !math.IsNaN(ca) || !math.IsNaN(cb) {
		if math.IsNaN(cb) || (!math.IsNaN(ca) && ca > cb) {
			return true
		}
		if math.IsNaN(ca) || cb > ca {
			return false
		}
	}
	return cmp.Less(aName, bName)
}
