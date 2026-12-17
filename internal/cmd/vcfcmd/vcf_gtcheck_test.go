package vcfcmd

import (
	"fmt"
	"math/rand/v2"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/compgenlab/cgkit/internal/gtcheck"
)

func TestParseDosage(t *testing.T) {
	cases := map[string]gtcheck.Genotype{
		"0/0": gtcheck.HomRef, "0|1": gtcheck.Het, "1/0": gtcheck.Het, "1|1": gtcheck.HomAlt,
		"./.": gtcheck.Missing, "0/.": gtcheck.Missing, "1": gtcheck.Missing, ".": gtcheck.Missing,
		"0/2": gtcheck.Missing, "": gtcheck.Missing, "0/1/1": gtcheck.Missing,
	}
	for gt, want := range cases {
		if got := parseDosage(gt); got != want {
			t.Errorf("parseDosage(%q) = %d, want %d", gt, got, want)
		}
	}
}

func TestLibNameFromPath(t *testing.T) {
	cases := map[string]string{
		"/data/S01.bam":         "S01",
		"S01.cram":              "S01",
		"out/S01.counts.txt":    "S01",
		"out/S01.counts.txt.gz": "S01",
		"S01.tsv":               "S01",
		"S01.sorted.bam":        "S01.sorted",
		"weird":                 "weird",
	}
	for p, want := range cases {
		if got := libNameFromPath(p); got != want {
			t.Errorf("libNameFromPath(%q) = %q, want %q", p, got, want)
		}
	}
}

// gtCheckFixture writes a cohort VCF (contigs spelled "1", "X") and
// sam-vcfcount-style tables (contigs spelled "chr1") for libraries drawn from
// the given individuals, and returns the VCF path and the counts paths.
func gtCheckFixture(t *testing.T, nInd, nSites int, libs map[string]int) (string, []string) {
	t.Helper()
	dir := t.TempDir()
	r := rand.New(rand.NewPCG(7, 11))
	bases := "ACGT"

	type site struct {
		chrom    string
		pos      int
		ref, alt byte
		gts      []int
	}
	var sites []site
	for s := range nSites {
		ref := bases[r.IntN(4)]
		alt := bases[(strings.IndexByte(bases, ref)+1+r.IntN(3))%4]
		af := 0.1 + 0.8*r.Float64()
		gts := make([]int, nInd)
		for i := range gts {
			for range 2 {
				if r.Float64() < af {
					gts[i]++
				}
			}
		}
		chrom := "1"
		if s%50 == 49 {
			chrom = "X" // dropped unless --include-sex
		}
		sites = append(sites, site{chrom, 1000 + 10*s, ref, alt, gts})
	}

	var vb strings.Builder
	vb.WriteString("##fileformat=VCFv4.2\n##contig=<ID=1>\n##contig=<ID=X>\n")
	vb.WriteString("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
	vb.WriteString("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT")
	for i := range nInd {
		fmt.Fprintf(&vb, "\tS%02d", i)
	}
	vb.WriteString("\n")
	gtStr := []string{"0/0", "0/1", "1/1"}
	for _, s := range sites {
		fmt.Fprintf(&vb, "%s\t%d\t.\t%c\t%c\t.\tPASS\t.\tGT", s.chrom, s.pos, s.ref, s.alt)
		for _, g := range s.gts {
			vb.WriteString("\t" + gtStr[g])
		}
		vb.WriteString("\n")
	}
	// An indel and a multiallelic record, both ignored.
	fmt.Fprintf(&vb, "1\t999999\t.\tA\tAT\t.\tPASS\t.\tGT%s\n", strings.Repeat("\t0/1", nInd))
	fmt.Fprintf(&vb, "1\t999998\t.\tA\tC,G\t.\tPASS\t.\tGT%s\n", strings.Repeat("\t0/1", nInd))
	vcfPath := filepath.Join(dir, "cohort.vcf")
	if err := os.WriteFile(vcfPath, []byte(vb.String()), 0o644); err != nil {
		t.Fatal(err)
	}

	var paths []string
	for name, ind := range libs {
		var cb strings.Builder
		fmt.Fprintf(&cb, "## program: test\n## bam-input: /data/%s.bam\n", name)
		cb.WriteString("chrom\tpos\tref\talt\tref_count\talt_count\n")
		for k, s := range sites {
			if k%3 == 0 {
				continue // not expressed
			}
			refN, altN := 20, 0
			switch s.gts[ind] {
			case 1:
				refN, altN = 10, 10
			case 2:
				refN, altN = 0, 20
			}
			fmt.Fprintf(&cb, "chr%s\t%d\t%c\t%c\t%d\t%d\n", s.chrom, s.pos, s.ref, s.alt, refN, altN)
		}
		p := filepath.Join(dir, "lib_"+name+".txt")
		if err := os.WriteFile(p, []byte(cb.String()), 0o644); err != nil {
			t.Fatal(err)
		}
		paths = append(paths, p)
	}
	return vcfPath, paths
}

// readGtTable parses a vcf-gtcheck output file into rows keyed by column name.
func readGtTable(t *testing.T, path string) []map[string]string {
	t.Helper()
	data, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	var cols []string
	var rows []map[string]string
	for _, line := range strings.Split(strings.TrimSpace(string(data)), "\n") {
		if strings.HasPrefix(line, "##") {
			continue
		}
		f := strings.Split(line, "\t")
		if cols == nil {
			cols = f
			continue
		}
		row := map[string]string{}
		for i, c := range cols {
			row[c] = f[i]
		}
		rows = append(rows, row)
	}
	return rows
}

func TestVcfGtCheck(t *testing.T) {
	// S00 and S01 are themselves; the library labelled S02 is S05.
	vcfPath, counts := gtCheckFixture(t, 30, 600, map[string]int{"S00": 0, "S01": 1, "S02": 5})
	dir := filepath.Dir(vcfPath)
	out := filepath.Join(dir, "calls.txt")
	matrix := filepath.Join(dir, "matrix.txt")
	stderr := runVcf(t, append([]string{"vcf-gtcheck", "-o", out, "--matrix", matrix, vcfPath}, counts...)...)

	if !strings.Contains(stderr, "2 not biallelic SNVs") || !strings.Contains(stderr, "12 chrX/Y/M") {
		t.Errorf("summary line: %q", stderr)
	}
	rows := readGtTable(t, out)
	if len(rows) != 3 {
		t.Fatalf("want 3 rows, got %d", len(rows))
	}
	got := map[string]map[string]string{}
	for _, r := range rows {
		got[r["sample"]] = r
	}
	for _, s := range []string{"S00", "S01"} {
		if r := got[s]; r["best"] != s || r["status"] != "PASS" || r["reverse"] != s {
			t.Errorf("%s: %v", s, r)
		}
	}
	if r := got["S02"]; r["best"] != "S05" || r["status"] != "MISMATCH" || r["expected"] != "S02" {
		t.Errorf("S02 (S05's library): %v", r)
	}

	if m := readGtTable(t, matrix); len(m) != 3*30 {
		t.Errorf("matrix rows %d, want 90", len(m))
	}

	// --expected says the S02 library is S05: now it passes.
	exp := filepath.Join(dir, "expected.txt")
	if err := os.WriteFile(exp, []byte("# lib\tindividual\nS00 S00\nS01 S01\nS02 S05\n"), 0o644); err != nil {
		t.Fatal(err)
	}
	runVcf(t, append([]string{"vcf-gtcheck", "-o", out, "--expected", exp, vcfPath}, counts...)...)
	for _, r := range readGtTable(t, out) {
		if r["status"] != "PASS" {
			t.Errorf("with --expected: %v", r)
		}
	}

	// --names renames the libraries in argument order.
	runVcf(t, append([]string{"vcf-gtcheck", "-o", out, "--names", "a,b,c", vcfPath}, counts...)...)
	for _, r := range readGtTable(t, out) {
		if !strings.Contains("abc", r["sample"]) || r["expected"] != "." {
			t.Errorf("with --names: %v", r)
		}
	}
}

func TestVcfGtCheckExcludeAndErrors(t *testing.T) {
	vcfPath, counts := gtCheckFixture(t, 10, 100, map[string]int{"S00": 0})
	dir := filepath.Dir(vcfPath)
	out := filepath.Join(dir, "calls.txt")

	// Exclude every chr1 site in the fixture: nothing left to score.
	var ex strings.Builder
	for s := range 100 {
		fmt.Fprintf(&ex, "chr1\t%d\n", 1000+10*s)
	}
	exPath := filepath.Join(dir, "exclude.txt")
	if err := os.WriteFile(exPath, []byte(ex.String()), 0o644); err != nil {
		t.Fatal(err)
	}
	stderr := runVcf(t, append([]string{"vcf-gtcheck", "-o", out, "--exclude", exPath, vcfPath}, counts...)...)
	if !strings.Contains(stderr, "0 sites used") || !strings.Contains(stderr, "98 excluded") {
		t.Errorf("exclude summary: %q", stderr)
	}
	if r := readGtTable(t, out); len(r) != 1 || r[0]["status"] != "LOW_SITES" {
		t.Errorf("everything excluded: %v", r)
	}

	// REDIportal as downloaded: a header row and extra columns.
	var redi strings.Builder
	redi.WriteString("Region\tPosition\tRef\tEd\tStrand\tdb\n")
	for s := range 100 {
		fmt.Fprintf(&redi, "chr1\t%d\tA\tG\t+\tA\n", 1000+10*s)
	}
	rediPath := filepath.Join(dir, "redi.txt")
	if err := os.WriteFile(rediPath, []byte(redi.String()), 0o644); err != nil {
		t.Fatal(err)
	}
	stderr = runVcf(t, append([]string{"vcf-gtcheck", "-o", out, "--exclude", rediPath, vcfPath}, counts...)...)
	if !strings.Contains(stderr, "98 excluded") {
		t.Errorf("REDIportal-style exclude summary: %q", stderr)
	}
	// Only the first line may be a header: a bad position later is an error.
	badEx := filepath.Join(dir, "badex.txt")
	_ = os.WriteFile(badEx, []byte("chr1\t1000\nchr1\tx\n"), 0o644)
	if err := runVcfErr(t, append([]string{"vcf-gtcheck", "--exclude", badEx, vcfPath}, counts...)...); err == nil || !strings.Contains(err.Error(), "position") {
		t.Errorf("want position error past the header, got %v", err)
	}

	if err := runVcfErr(t, append([]string{"vcf-gtcheck", "--names", "a,b", vcfPath}, counts...)...); err == nil {
		t.Error("want error for --names count mismatch")
	}
	if err := runVcfErr(t, "vcf-gtcheck", "--mono-rate", "1", vcfPath, counts[0]); err == nil {
		t.Error("want error for --mono-rate 1")
	}
	// A site listed twice in one library is refused, wherever the repeat is.
	orig, err := os.ReadFile(counts[0])
	if err != nil {
		t.Fatal(err)
	}
	lines := strings.Split(strings.TrimRight(string(orig), "\n"), "\n")
	dup := filepath.Join(dir, "dup.txt")
	_ = os.WriteFile(dup, []byte(string(orig)+lines[len(lines)/2]+"\n"), 0o644)
	if err := runVcfErr(t, "vcf-gtcheck", vcfPath, dup); err == nil || !strings.Contains(err.Error(), "appears twice") {
		t.Errorf("want duplicate-site error, got %v", err)
	}

	bad := filepath.Join(dir, "bad.txt")
	_ = os.WriteFile(bad, []byte("a\tb\n1\t2\n"), 0o644)
	if err := runVcfErr(t, "vcf-gtcheck", vcfPath, bad); err == nil || !strings.Contains(err.Error(), "sam-vcfcount") {
		t.Errorf("want sam-vcfcount header error, got %v", err)
	}
}
