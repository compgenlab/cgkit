package vcfcmd

import (
	"bufio"
	"compress/gzip"
	"errors"
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"
	"slices"
	"strconv"
	"strings"

	"github.com/compgenlab/cghts/vcf"
	"github.com/compgenlab/cgkit/internal/buildinfo"
	"github.com/compgenlab/cgkit/internal/gtcheck"
	"github.com/spf13/cobra"
)

type gtCheckOpts struct {
	output     string
	matrix     string
	names      []string
	expected   string
	exclude    string
	minAF      float64
	maxAF      float64
	includeSex bool
	passing    bool
	params     gtcheck.Params
	thresholds gtcheck.Thresholds
}

var gtCheck gtCheckOpts

var vcfGtCheckCmd = &cobra.Command{
	GroupID:     "vcfcmd",
	Annotations: map[string]string{"since": "v0.8.0"},
	Use:         "vcf-gtcheck <genotypes.vcf.gz> <counts.txt>...",
	Short:       "Check sample identity: score read counts against every genotyped individual",
	Long: `Confirm that sequenced libraries (typically RNA-seq) come from the individuals
they are labelled as, by scoring each library's read counts against the
genotypes of every individual in a cohort VCF (all-vs-all).

The counts come from sam-vcfcount, run once per library against the same VCF:

  cgkit sam-vcfcount --snvs --min-depth 1 lib.bam cohort.vcf.gz > lib.counts.txt
  cgkit vcf-gtcheck cohort.vcf.gz *.counts.txt > gtcheck.txt

A library is named by the "## bam-input:" line sam-vcfcount writes (the file
name less .bam/.cram/.sam), else by the counts file's name; --names overrides.
Each library is expected to be the individual of the same name unless
--expected gives a two-column file (library, individual); a library with no
expected individual among the VCF's samples cannot be called a swap.

Sites are the VCF's biallelic SNVs with a cohort allele frequency between
--min-af and --max-af, on autosomes unless --include-sex. A sample with no
ALT call at a site is hom-ref there, as in any joint-called, array or imputed
VCF. --exclude drops listed sites (one "chrom pos" per line, 1-based, '#'
comments allowed, further columns ignored, gzip read), e.g. known RNA editing
sites, which otherwise read as alt alleles at hom-ref sites. REDIportal's
table can be given as downloaded: a first line with a non-numeric position is
taken as a header.

At each site the reads are classified: "both" alleles needs --min-allele-reads
and --min-allele-frac for each; an allele below --min-allele-frac is error;
anything between is ambiguous and skipped for concordance. Against a candidate:

  reads show     candidate          outcome
  both alleles   het                match
  both alleles   homozygous         mismatch
  one allele     same homozygote    match
  one allele     other homozygote   mismatch
  one allele     het                neutral (allele-specific expression)

LOD is log10 P(reads | candidate's genotypes) / P(reads | random person at the
cohort's allele frequencies). Homozygous sites read the other allele at
--error-rate; a het is binomial(0.5) except that with probability --mono-rate
it expresses one allele; with probability --outlier-rate a site says nothing
(editing, mismapping), which caps what one bad site can cost.

Candidates are ranked by LOD. Status, first that applies:
  LOW_SITES   best candidate has fewer than --min-sites informative sites
  NO_MATCH    best candidate's LOD is below --min-lod (not in the cohort, or
              a mixed library: see best_hom_minor_frac)
  MISMATCH    best candidate is not the expected individual (a swap)
  AMBIGUOUS   best beats the second by less than --min-margin (a relative?)
  NOT_MUTUAL  the best candidate scores higher against another library
              (two libraries from one person)
  PASS        none of the above

Output, one row per library: sample expected usable_sites best best_lod
best_concordance best_informative best_hom_minor_frac second second_lod margin
expected_lod reverse status. best_hom_minor_frac is the fraction of reads at
the best candidate's homozygous sites carrying the other allele: near the
error rate for a clean library, raised by contamination.

--matrix FILE writes every library-candidate pair (long format, for plotting):
sample candidate sites informative matches mismatches neutral concordance lod
hom_minor_frac.

Counts files are local (gzip read when named .gz) and held in memory, one
entry per covered site per library. The VCF is streamed.`,
	Args: cobra.MinimumNArgs(2),
	RunE: func(cmd *cobra.Command, args []string) error {
		return runVcfGtCheck(cmd, args[0], args[1:], &gtCheck)
	},
}

func init() {
	f := vcfGtCheckCmd.Flags()
	addOutputFlag(vcfGtCheckCmd, &gtCheck.output)
	f.StringVar(&gtCheck.matrix, "matrix", "", "Also write every library-candidate score to this file")
	f.StringSliceVar(&gtCheck.names, "names", nil, "Library names, one per counts file, in order (comma-separated)")
	f.StringVar(&gtCheck.expected, "expected", "", "Two-column file: library, expected individual (default: same name)")
	f.StringVar(&gtCheck.exclude, "exclude", "", "Sites to drop: chrom pos (1-based) per line, e.g. RNA editing sites")
	f.Float64Var(&gtCheck.minAF, "min-af", 0.05, "Minimum cohort alternate allele frequency")
	f.Float64Var(&gtCheck.maxAF, "max-af", 0.95, "Maximum cohort alternate allele frequency")
	f.BoolVar(&gtCheck.includeSex, "include-sex", false, "Keep chrX, chrY and chrM sites")
	f.BoolVar(&gtCheck.passing, "passing", false, "Only use VCF records that pass FILTER")

	p := gtcheck.DefaultParams()
	f.IntVar(&gtCheck.params.MinDepth, "min-depth", p.MinDepth, "Minimum ref+alt reads for a site to count")
	f.IntVar(&gtCheck.params.MinAlleleReads, "min-allele-reads", p.MinAlleleReads, "Minimum reads to call an allele present")
	f.Float64Var(&gtCheck.params.MinAlleleFrac, "min-allele-frac", p.MinAlleleFrac, "Minimum read fraction to call an allele present (below it: error)")
	f.Float64Var(&gtCheck.params.ErrorRate, "error-rate", p.ErrorRate, "Per-read rate of the other allele at a homozygous site")
	f.Float64Var(&gtCheck.params.MonoRate, "mono-rate", p.MonoRate, "Probability a het site expresses one allele")
	f.Float64Var(&gtCheck.params.OutlierRate, "outlier-rate", p.OutlierRate, "Probability a site's reads say nothing about the genotype")

	t := gtcheck.DefaultThresholds()
	f.IntVar(&gtCheck.thresholds.MinSites, "min-sites", t.MinSites, "Informative sites the best candidate needs")
	f.Float64Var(&gtCheck.thresholds.MinLOD, "min-lod", t.MinLOD, "LOD the best candidate needs over a random person")
	f.Float64Var(&gtCheck.thresholds.MinMargin, "min-margin", t.MinMargin, "LOD the best candidate needs over the second best")
}

// gtSiteKey identifies a biallelic SNV, its chromosome in canonical spelling
// so that chr1 in a counts file meets 1 in the VCF.
type gtSiteKey struct {
	chrom    string
	pos      int
	ref, alt byte
}

func canonChrom(c string) string {
	if k, ok := vcf.CanonicalContig(c); ok {
		return k
	}
	return c
}

func isSexOrMito(chrom string) bool {
	switch canonChrom(chrom) {
	case "X", "Y", "MT":
		return true
	}
	return false
}

// gtCounts holds every library's counts, keyed through one shared site index
// so a site seen by many libraries is stored once. chroms interns contig
// names: a key's chrom would otherwise be a substring of its input line and
// keep the whole line alive.
//
// Every library is held in memory at once (the VCF is read in one pass, and
// each site needs all libraries), so the per-library table is a sorted slice
// of 12-byte entries rather than a map: measured, a map[int32]Counts cost
// ~90 bytes per (library, covered site), 9 GB for 100 RNA-seq libraries with
// 1M covered sites each.
type gtCounts struct {
	sites  map[gtSiteKey]int32
	chroms map[string]string
	libs   []gtLibCounts
}

// gtLibSite is one library's reads at one site, by shared site index.
type gtLibSite struct {
	idx      int32
	ref, alt uint32
}

// gtLibCounts is one library's sites, sorted by idx.
type gtLibCounts []gtLibSite

func (lc gtLibCounts) get(idx int32) (gtcheck.Counts, bool) {
	i, ok := slices.BinarySearchFunc(lc, idx, func(e gtLibSite, t int32) int {
		return int(e.idx) - int(t)
	})
	if !ok {
		return gtcheck.Counts{}, false
	}
	return gtcheck.Counts{Ref: int(lc[i].ref), Alt: int(lc[i].alt)}, true
}

func (gc *gtCounts) intern(chrom string) string {
	if c, ok := gc.chroms[chrom]; ok {
		return c
	}
	c := strings.Clone(chrom)
	gc.chroms[c] = c
	return c
}

func runVcfGtCheck(cmd *cobra.Command, vcfPath string, countPaths []string, o *gtCheckOpts) error {
	if err := o.params.Validate(); err != nil {
		return err
	}
	if !(o.minAF >= 0 && o.minAF <= o.maxAF && o.maxAF <= 1) {
		return fmt.Errorf("--min-af and --max-af must satisfy 0 <= min <= max <= 1")
	}
	if len(o.names) > 0 && len(o.names) != len(countPaths) {
		return fmt.Errorf("--names has %d names for %d counts files", len(o.names), len(countPaths))
	}

	excluded, err := readGtExclude(o.exclude)
	if err != nil {
		return err
	}

	gc := &gtCounts{sites: map[gtSiteKey]int32{}, chroms: map[string]string{}}
	libNames := make([]string, len(countPaths))
	for i, p := range countPaths {
		name, counts, err := readGtCounts(gc, p)
		if err != nil {
			return err
		}
		if len(o.names) > 0 {
			name = o.names[i]
		}
		libNames[i] = name
		gc.libs = append(gc.libs, counts)
	}

	expected := map[string]string{}
	for _, n := range libNames {
		expected[n] = n
	}
	if o.expected != "" {
		if expected, err = readGtExpected(o.expected); err != nil {
			return err
		}
	}

	r, err := openVcfInput(cmd, vcfPath)
	if err != nil {
		return err
	}
	defer r.Close()
	header, err := r.Header()
	if err != nil {
		return fmt.Errorf("reading header of %s: %w", vcfPath, err)
	}
	cands := header.Samples()
	if len(cands) == 0 {
		return fmt.Errorf("%s has no samples", vcfPath)
	}

	m, err := gtcheck.NewMatrix(o.params, libNames, cands)
	if err != nil {
		return err
	}

	var sum gtCheckSummary
	gts := make([]gtcheck.Genotype, len(cands))
	counts := make([]gtcheck.Counts, len(libNames))
	has := make([]bool, len(libNames))
	for {
		rec, err := r.NextRecord()
		if errors.Is(err, io.EOF) {
			break
		}
		if err != nil {
			return fmt.Errorf("reading %s: %w", vcfPath, err)
		}
		sum.records++
		key, ok := snvKey(rec)
		if !ok {
			sum.notSNV++
			continue
		}
		if !o.includeSex && isSexOrMito(rec.Chrom) {
			sum.sex++
			continue
		}
		if o.passing && rec.IsFiltered() {
			sum.filtered++
			continue
		}
		if excluded[gtSiteKey{chrom: key.chrom, pos: key.pos}] {
			sum.excluded++
			continue
		}
		idx, ok := gc.sites[key]
		if !ok {
			sum.uncovered++
			continue
		}
		af, called := readGtDosages(rec, gts)
		if called == 0 || af < o.minAF || af > o.maxAF {
			sum.af++
			continue
		}
		covered := false
		for i, lib := range gc.libs {
			counts[i], has[i] = lib.get(idx)
			covered = covered || has[i]
		}
		if !covered {
			sum.uncovered++
			continue
		}
		if err := m.AddSite(gts, af, counts, has); err != nil {
			return err
		}
		sum.used++
	}
	sum.report(cmd.ErrOrStderr(), len(gc.sites))

	calls := m.Calls(expected, o.thresholds)
	if err := writeGtCalls(cmd, o, m, calls); err != nil {
		return err
	}
	if o.matrix != "" {
		return writeGtMatrix(cmd, o, m)
	}
	return nil
}

type gtCheckSummary struct {
	records, notSNV, sex, filtered, excluded, uncovered, af, used int
}

func (s gtCheckSummary) report(w io.Writer, countSites int) {
	fmt.Fprintf(w, "vcf-gtcheck: %d records read; %d sites used; skipped: %d not biallelic SNVs, %d chrX/Y/M, %d FILTERed, %d excluded, %d with no counts, %d outside AF range\n",
		s.records, s.used, s.notSNV, s.sex, s.filtered, s.excluded, s.uncovered, s.af)
	if s.used == 0 {
		fmt.Fprintf(w, "vcf-gtcheck: warning: no sites used (%d sites in the counts files); were the counts made from this VCF?\n", countSites)
	}
}

// snvKey returns a record's key if it is a biallelic SNV.
func snvKey(rec *vcf.VcfRecord) (gtSiteKey, bool) {
	alts := rec.Alt()
	if len(alts) != 1 || len(rec.Ref) != 1 || len(alts[0]) != 1 {
		return gtSiteKey{}, false
	}
	ref, alt := upperBase(rec.Ref[0]), upperBase(alts[0][0])
	if !isACGT(ref) || !isACGT(alt) || ref == alt {
		return gtSiteKey{}, false
	}
	return gtSiteKey{chrom: canonChrom(rec.Chrom), pos: rec.Pos, ref: ref, alt: alt}, true
}

func upperBase(b byte) byte {
	if b >= 'a' && b <= 'z' {
		return b - 'a' + 'A'
	}
	return b
}

func isACGT(b byte) bool { return b == 'A' || b == 'C' || b == 'G' || b == 'T' }

// readGtDosages fills gts from each sample's GT and returns the cohort
// alternate allele frequency over called samples and the number called.
// Anything but a diploid 0/1 call (haploid, partial, other allele) is Missing.
func readGtDosages(rec *vcf.VcfRecord, gts []gtcheck.Genotype) (float64, int) {
	k := rec.FormatIndex("GT")
	var alt, called int
	for i := range gts {
		g := gtcheck.Missing
		if k >= 0 {
			g = parseDosage(rec.SampleField(i, k))
		}
		gts[i] = g
		if g != gtcheck.Missing {
			called++
			alt += int(g)
		}
	}
	if called == 0 {
		return 0, 0
	}
	return float64(alt) / float64(2*called), called
}

func parseDosage(gt string) gtcheck.Genotype {
	if len(gt) != 3 || (gt[1] != '/' && gt[1] != '|') {
		return gtcheck.Missing
	}
	var d gtcheck.Genotype
	for _, a := range []byte{gt[0], gt[2]} {
		switch a {
		case '0':
		case '1':
			d++
		default:
			return gtcheck.Missing
		}
	}
	return d
}

// readGtCounts reads one sam-vcfcount table into gc's shared site index and
// returns the library's name and counts. Only SNV rows are kept.
func readGtCounts(gc *gtCounts, path string) (string, gtLibCounts, error) {
	rc, err := openMaybeGzip(path)
	if err != nil {
		return "", nil, err
	}
	defer rc.Close()

	name := libNameFromPath(path)
	var counts gtLibCounts
	var col map[string]int
	need := []string{"chrom", "pos", "ref", "alt", "ref_count", "alt_count"}
	sc := bufio.NewScanner(rc)
	sc.Buffer(make([]byte, 64*1024), 16*1024*1024)
	line := 0
	for sc.Scan() {
		line++
		text := sc.Text()
		if text == "" {
			continue
		}
		if strings.HasPrefix(text, "##") {
			if v, ok := strings.CutPrefix(text, "## bam-input: "); ok {
				name = libNameFromPath(strings.TrimSpace(v))
			}
			continue
		}
		fields := strings.Split(text, "\t")
		if col == nil {
			col = map[string]int{}
			for i, h := range fields {
				col[strings.TrimPrefix(h, "#")] = i
			}
			for _, n := range need {
				if _, ok := col[n]; !ok {
					return "", nil, fmt.Errorf("%s: header has no %q column; is this sam-vcfcount output?", path, n)
				}
			}
			continue
		}
		get := func(n string) string {
			if i := col[n]; i < len(fields) {
				return fields[i]
			}
			return ""
		}
		ref, alt := get("ref"), get("alt")
		if len(ref) != 1 || len(alt) != 1 {
			continue
		}
		pos, err1 := strconv.Atoi(get("pos"))
		refN, err2 := strconv.Atoi(get("ref_count"))
		altN, err3 := strconv.Atoi(get("alt_count"))
		if err := errors.Join(err1, err2, err3); err != nil {
			return "", nil, fmt.Errorf("%s:%d: %w", path, line, err)
		}
		if refN < 0 || altN < 0 || refN > math.MaxUint32 || altN > math.MaxUint32 {
			return "", nil, fmt.Errorf("%s:%d: read counts %d,%d out of range", path, line, refN, altN)
		}
		key := gtSiteKey{chrom: gc.intern(canonChrom(get("chrom"))), pos: pos, ref: upperBase(ref[0]), alt: upperBase(alt[0])}
		idx, ok := gc.sites[key]
		if !ok {
			idx = int32(len(gc.sites))
			gc.sites[key] = idx
		}
		counts = append(counts, gtLibSite{idx: idx, ref: uint32(refN), alt: uint32(altN)})
	}
	if err := sc.Err(); err != nil {
		return "", nil, fmt.Errorf("reading %s: %w", path, err)
	}
	if col == nil {
		return "", nil, fmt.Errorf("%s: no header line; is this sam-vcfcount output?", path)
	}
	slices.SortFunc(counts, func(a, b gtLibSite) int { return int(a.idx) - int(b.idx) })
	for i := 1; i < len(counts); i++ {
		if counts[i].idx == counts[i-1].idx {
			for k, idx := range gc.sites {
				if idx == counts[i].idx {
					return "", nil, fmt.Errorf("%s: %s:%d %c>%c appears twice", path, k.chrom, k.pos, k.ref, k.alt)
				}
			}
		}
	}
	return name, counts, nil
}

// libNameFromPath strips the directory, a .gz, and one alignment or table
// extension.
func libNameFromPath(p string) string {
	base := filepath.Base(p)
	base = strings.TrimSuffix(base, ".gz")
	for _, ext := range []string{".bam", ".cram", ".sam", ".txt", ".tsv"} {
		if s, ok := strings.CutSuffix(base, ext); ok {
			return strings.TrimSuffix(s, ".counts")
		}
	}
	return base
}

func openMaybeGzip(path string) (io.ReadCloser, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	if !strings.HasSuffix(path, ".gz") {
		return f, nil
	}
	gz, err := gzip.NewReader(f)
	if err != nil {
		f.Close()
		return nil, fmt.Errorf("%s: %w", path, err)
	}
	return struct {
		io.Reader
		io.Closer
	}{gz, f}, nil
}

// readGtExclude reads "chrom pos" lines; the key's ref/alt are left zero so it
// matches a position whatever the alleles. Further columns are ignored, and a
// first line whose position is not a number is a header (REDIportal's table
// starts "Region Position Ref Ed ..."); a bad position anywhere else is an
// error, so a malformed file is not silently half-read.
func readGtExclude(path string) (map[gtSiteKey]bool, error) {
	out := map[gtSiteKey]bool{}
	if path == "" {
		return out, nil
	}
	first := true
	err := readGtColumns(path, 2, func(f []string, line int) error {
		pos, err := strconv.Atoi(f[1])
		if err != nil && first {
			first = false
			return nil
		}
		first = false
		if err != nil {
			return fmt.Errorf("%s:%d: position %q: %w", path, line, f[1], err)
		}
		out[gtSiteKey{chrom: canonChrom(f[0]), pos: pos}] = true
		return nil
	})
	return out, err
}

func readGtExpected(path string) (map[string]string, error) {
	out := map[string]string{}
	err := readGtColumns(path, 2, func(f []string, line int) error {
		if prev, ok := out[f[0]]; ok && prev != f[1] {
			return fmt.Errorf("%s:%d: %s is expected as both %s and %s", path, line, f[0], prev, f[1])
		}
		out[f[0]] = f[1]
		return nil
	})
	return out, err
}

// readGtColumns calls fn with the whitespace-separated fields of each
// non-blank, non-comment line, which must have at least n fields.
func readGtColumns(path string, n int, fn func([]string, int) error) error {
	rc, err := openMaybeGzip(path)
	if err != nil {
		return err
	}
	defer rc.Close()
	sc := bufio.NewScanner(rc)
	line := 0
	for sc.Scan() {
		line++
		text := strings.TrimSpace(sc.Text())
		if text == "" || text[0] == '#' {
			continue
		}
		f := strings.Fields(text)
		if len(f) < n {
			return fmt.Errorf("%s:%d: want %d columns, got %d", path, line, n, len(f))
		}
		if err := fn(f, line); err != nil {
			return err
		}
	}
	return sc.Err()
}

func fmtGtFloat(x float64, prec int) string {
	switch {
	case math.IsNaN(x):
		return "."
	case math.IsInf(x, 1):
		return "inf"
	case math.IsInf(x, -1):
		return "-inf"
	}
	return strconv.FormatFloat(x, 'f', prec, 64)
}

func writeGtHeader(w io.Writer, cols ...string) {
	fmt.Fprintln(w, "## program: "+buildinfo.String())
	fmt.Fprintln(w, "## cmd: "+buildinfo.CommandLine())
	fmt.Fprintln(w, strings.Join(cols, "\t"))
}

func writeGtCalls(cmd *cobra.Command, o *gtCheckOpts, m *gtcheck.Matrix, calls []gtcheck.Call) error {
	out, closeFn, err := openOutput(cmd, o.output)
	if err != nil {
		return err
	}
	w := bufio.NewWriter(out)
	writeGtHeader(w, "sample", "expected", "usable_sites", "best", "best_lod", "best_concordance",
		"best_informative", "best_hom_minor_frac", "second", "second_lod", "margin", "expected_lod",
		"reverse", "status")
	name := func(names []string, j int) string {
		if j < 0 {
			return "."
		}
		return names[j]
	}
	for i, c := range calls {
		row := []string{c.Sample, name(m.Candidates, c.ExpectedIdx), strconv.Itoa(c.UsableSites)}
		if c.Best >= 0 {
			b := m.Score(i, c.Best)
			row = append(row, m.Candidates[c.Best], fmtGtFloat(b.LOD(), 2), fmtGtFloat(b.Concordance(), 4),
				strconv.Itoa(b.Informative()), fmtGtFloat(b.HomMinorFrac(), 4))
		} else {
			row = append(row, ".", ".", ".", "0", ".")
		}
		if c.Second >= 0 {
			row = append(row, m.Candidates[c.Second], fmtGtFloat(m.Score(i, c.Second).LOD(), 2))
		} else {
			row = append(row, ".", ".")
		}
		row = append(row, fmtGtFloat(c.Margin, 2))
		if c.ExpectedIdx >= 0 {
			row = append(row, fmtGtFloat(m.Score(i, c.ExpectedIdx).LOD(), 2))
		} else {
			row = append(row, ".")
		}
		row = append(row, name(m.Observed, c.Reverse), string(c.Status))
		fmt.Fprintln(w, strings.Join(row, "\t"))
	}
	if err := w.Flush(); err != nil {
		return err
	}
	if closeFn != nil {
		return closeFn()
	}
	return nil
}

func writeGtMatrix(cmd *cobra.Command, o *gtCheckOpts, m *gtcheck.Matrix) error {
	out, closeFn, err := openOutput(cmd, o.matrix)
	if err != nil {
		return err
	}
	w := bufio.NewWriter(out)
	writeGtHeader(w, "sample", "candidate", "sites", "informative", "matches", "mismatches", "neutral",
		"concordance", "lod", "hom_minor_frac")
	for i, s := range m.Observed {
		for j, c := range m.Candidates {
			sc := m.Score(i, j)
			fmt.Fprintln(w, strings.Join([]string{s, c, strconv.Itoa(sc.Sites), strconv.Itoa(sc.Informative()),
				strconv.Itoa(sc.Matches), strconv.Itoa(sc.Mismatches), strconv.Itoa(sc.Neutral),
				fmtGtFloat(sc.Concordance(), 4), fmtGtFloat(sc.LOD(), 2), fmtGtFloat(sc.HomMinorFrac(), 4)}, "\t"))
		}
	}
	if err := w.Flush(); err != nil {
		return err
	}
	if closeFn != nil {
		return closeFn()
	}
	return nil
}
