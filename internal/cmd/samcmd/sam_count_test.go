package samcmd

import (
	"bytes"
	"io"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/compgenlab/cghts/htsio"
	"github.com/compgenlab/cgkit/internal/cmdtest"
)

// The annotation, 0-based half-open:
//
//	G1 (+)  T1: [100,200) [300,400)
//	        T2: [100,200) [500,600)
//	G2 (-)  T3: [700,800)
const countGTF = `chr1	t	gene	101	600	.	+	.	gene_id "G1"; gene_name "One"; gene_type "protein_coding";
chr1	t	transcript	101	400	.	+	.	gene_id "G1"; transcript_id "T1"; gene_name "One"; gene_type "protein_coding";
chr1	t	exon	101	200	.	+	.	gene_id "G1"; transcript_id "T1"; gene_name "One"; gene_type "protein_coding";
chr1	t	exon	301	400	.	+	.	gene_id "G1"; transcript_id "T1"; gene_name "One"; gene_type "protein_coding";
chr1	t	transcript	101	600	.	+	.	gene_id "G1"; transcript_id "T2"; gene_name "One"; gene_type "protein_coding";
chr1	t	exon	101	200	.	+	.	gene_id "G1"; transcript_id "T2"; gene_name "One"; gene_type "protein_coding";
chr1	t	exon	501	600	.	+	.	gene_id "G1"; transcript_id "T2"; gene_name "One"; gene_type "protein_coding";
chr1	t	gene	701	800	.	-	.	gene_id "G2"; gene_name "Two"; gene_type "lncRNA";
chr1	t	exon	701	800	.	-	.	gene_id "G2"; transcript_id "T3"; gene_name "Two"; gene_type "lncRNA";
`

// The reads, coordinate-sorted (SAM 1-based positions; spans 0-based):
//
//	edge   [80,101)                  touches only G1's first exon base
//	u1     [150,200)                 G1, T1, T2, exon [100,200)
//	dup    flagged duplicate         never counted
//	p1/1   [180,200)  p1/2 [300,320) one fragment: G1 once, T1 once, T2 once
//	splA   [180,200) N [500,520)     G1, T1 (first exon), T2 (both)
//	splB   [190,200) N [300,310)     G1, T1, T2 (first exon)
//	intr   [250,270)                 intron: nothing, but a fragment
//	r7     [700,750) reverse         G2
//	r8     [750,770) forward         G2 unstranded; antisense when stranded
//
// Ten records, eight passing fragments; G1 gets five of them.
const countSAM = "@HD\tVN:1.6\tSO:coordinate\n" +
	"@SQ\tSN:chr1\tLN:1000\n" +
	"edge\t0\tchr1\t81\t60\t21M\t*\t0\t0\t*\t*\n" +
	"u1\t0\tchr1\t151\t60\t50M\t*\t0\t0\t*\t*\n" +
	"dup\t1024\tchr1\t161\t60\t20M\t*\t0\t0\t*\t*\n" +
	"p1\t99\tchr1\t181\t60\t20M\t=\t301\t140\t*\t*\n" +
	"splA\t0\tchr1\t181\t60\t20M300N20M\t*\t0\t0\t*\t*\n" +
	"splB\t0\tchr1\t191\t60\t10M100N10M\t*\t0\t0\t*\t*\n" +
	"intr\t0\tchr1\t251\t60\t20M\t*\t0\t0\t*\t*\n" +
	"p1\t147\tchr1\t301\t60\t20M\t=\t181\t-140\t*\t*\n" +
	"r7\t16\tchr1\t701\t60\t50M\t*\t0\t0\t*\t*\n" +
	"r8\t0\tchr1\t751\t60\t20M\t*\t0\t0\t*\t*\n"

func writeCountFiles(t *testing.T, sam string) (samPath, gtfPath string) {
	t.Helper()
	dir := t.TempDir()
	samPath = filepath.Join(dir, "in.sam")
	gtfPath = filepath.Join(dir, "genes.gtf")
	if err := os.WriteFile(samPath, []byte(sam), 0o644); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(gtfPath, []byte(countGTF), 0o644); err != nil {
		t.Fatal(err)
	}
	return samPath, gtfPath
}

// runSamCount runs sam-count and returns its table without the ## lines, and
// the ## lines on their own.
func runSamCountCmd(t *testing.T, args ...string) (table, comments string) {
	t.Helper()
	root, out := cmdtest.NewRoot(InitCmd, append([]string{"sam-count"}, args...)...)
	root.SetErr(io.Discard)
	if err := root.Execute(); err != nil {
		t.Fatalf("sam-count %v: %v", args, err)
	}
	var tb, cm strings.Builder
	for _, line := range strings.SplitAfter(out.String(), "\n") {
		if strings.HasPrefix(line, "##") {
			cm.WriteString(line)
		} else {
			tb.WriteString(line)
		}
	}
	return tb.String(), cm.String()
}

func TestSamCountGeneLevel(t *testing.T) {
	sam, gtfPath := writeCountFiles(t, countSAM)
	got, _ := runSamCountCmd(t, "--gtf", gtfPath, sam)
	want := "gene_id\tgene_name\tgene_type\ttranscript_ids\tchrom\tstart\tend\tstrand\tread_count\n" +
		"G1\tOne\tprotein_coding\tT1,T2\tchr1\t100\t600\t+\t5\n" +
		"G2\tTwo\tlncRNA\tT3\tchr1\t700\t800\t-\t2\n"
	if got != want {
		t.Errorf("got\n%s\nwant\n%s", got, want)
	}
}

func TestSamCountTranscriptAndExonLevels(t *testing.T) {
	sam, gtfPath := writeCountFiles(t, countSAM)
	got, _ := runSamCountCmd(t, "--gtf", gtfPath, "--level", "transcript", sam)
	// Transcripts count by compatibility: edge starts before the exon and
	// fits neither; p1 (its read 2 is in T1's second exon) and splB fit T1
	// alone, splA T2 alone, u1 both.
	want := "transcript_id\tgene_id\tgene_name\tgene_type\tchrom\tstart\tend\tstrand\tread_count\tunique_count\n" +
		"T1\tG1\tOne\tprotein_coding\tchr1\t100\t400\t+\t3\t2\n" +
		"T2\tG1\tOne\tprotein_coding\tchr1\t100\t600\t+\t2\t1\n" +
		"T3\tG2\tTwo\tlncRNA\tchr1\t700\t800\t-\t2\t2\n"
	if got != want {
		t.Errorf("transcript level: got\n%s\nwant\n%s", got, want)
	}

	got, _ = runSamCountCmd(t, "--gtf", gtfPath, "--level", "exon", sam)
	want = "gene_id\tgene_name\tgene_type\ttranscript_ids\tchrom\tstart\tend\tstrand\tread_count\n" +
		"G1\tOne\tprotein_coding\tT1,T2\tchr1\t100\t200\t+\t5\n" +
		"G1\tOne\tprotein_coding\tT1\tchr1\t300\t400\t+\t2\n" +
		"G1\tOne\tprotein_coding\tT2\tchr1\t500\t600\t+\t1\n" +
		"G2\tTwo\tlncRNA\tT3\tchr1\t700\t800\t-\t2\n"
	if got != want {
		t.Errorf("exon level: got\n%s\nwant\n%s", got, want)
	}
}

func TestSamCountStranded(t *testing.T) {
	sam, gtfPath := writeCountFiles(t, countSAM)
	// FR: every G1 read is forward (p1/2 is reverse, but read 2 flips), r7 is
	// on G2's strand and r8 is not. RF is the reverse.
	for _, tc := range []struct{ flag, g1, g2 string }{
		{"--library-fr", "5", "1"},
		{"--library-rf", "0", "1"},
		{"--library-unstranded", "5", "2"},
	} {
		got, comments := runSamCountCmd(t, "--gtf", gtfPath, tc.flag, sam)
		rows := strings.Split(strings.TrimSpace(got), "\n")
		if c := lastField(rows[1]); c != tc.g1 {
			t.Errorf("%s: G1 = %s, want %s", tc.flag, c, tc.g1)
		}
		if c := lastField(rows[2]); c != tc.g2 {
			t.Errorf("%s: G2 = %s, want %s", tc.flag, c, tc.g2)
		}
		if !strings.Contains(comments, "## library-orientation: "+strings.ToUpper(strings.TrimPrefix(tc.flag, "--library-"))) {
			t.Errorf("%s: header does not name the orientation:\n%s", tc.flag, comments)
		}
	}
}

func lastField(row string) string {
	f := strings.Split(row, "\t")
	return f[len(f)-1]
}

// --contained keeps reads lying wholly within one interval: u1, p1 (both
// mates, one fragment), r7, r8. --startonly counts read 1 by its 5' end:
// edge starts before the exon, and r7's 5' end is its alignment end as
// ngsutilsj takes it (750, still inside G2).
func TestSamCountContainedAndStartOnly(t *testing.T) {
	sam, gtfPath := writeCountFiles(t, countSAM)
	for _, tc := range []struct{ flag, g1, g2 string }{
		{"--contained", "2", "2"},
		{"--startonly", "4", "2"},
	} {
		got, _ := runSamCountCmd(t, "--gtf", gtfPath, tc.flag, sam)
		rows := strings.Split(strings.TrimSpace(got), "\n")
		if g1, g2 := lastField(rows[1]), lastField(rows[2]); g1 != tc.g1 || g2 != tc.g2 {
			t.Errorf("%s: G1 %s G2 %s, want %s %s", tc.flag, g1, g2, tc.g1, tc.g2)
		}
	}
}

// Lengths: G1's exons merged cover 300 bases, G2's 100. FPKM divides by the
// eight passing fragments in the file; TPM by the features' summed rates
// (5/300 + 2/100 = 0.0367).
func TestSamCountFpkmTpm(t *testing.T) {
	sam, gtfPath := writeCountFiles(t, countSAM)
	got, comments := runSamCountCmd(t, "--gtf", gtfPath, "--fpkm", "--tpm", sam)
	want := "gene_id\tgene_name\tgene_type\ttranscript_ids\tchrom\tstart\tend\tstrand\tread_count\tlength\tfpkm\ttpm\n" +
		"G1\tOne\tprotein_coding\tT1,T2\tchr1\t100\t600\t+\t5\t300\t2083333.3333\t454545.4545\n" +
		"G2\tTwo\tlncRNA\tT3\tchr1\t700\t800\t-\t2\t100\t2500000.0000\t545454.5455\n"
	if got != want {
		t.Errorf("got\n%s\nwant\n%s", got, want)
	}
	if !strings.Contains(comments, "## total-fragments: 8\n") {
		t.Errorf("header lacks the FPKM denominator:\n%s", comments)
	}
}

// A mate filtered out (here by --min-mapq) must not hold up the other: p1/1
// still counts, and the pending entry for its mate expires rather than
// suppressing a later read of the same name.
func TestSamCountFilteredMate(t *testing.T) {
	sam := strings.Replace(countSAM, "p1\t147\tchr1\t301\t60", "p1\t147\tchr1\t301\t0", 1)
	samPath, gtfPath := writeCountFiles(t, sam)
	got, comments := runSamCountCmd(t, "--gtf", gtfPath, "--level", "exon", "--min-mapq", "1", "--fpkm", samPath)
	rows := strings.Split(strings.TrimSpace(got), "\n")
	if !strings.Contains(rows[1], "\t5\t100\t") {
		t.Errorf("first exon row %q, want p1/1 still counted (5)", rows[1])
	}
	// [300,400) loses p1/2: only splB.
	if !strings.Contains(rows[2], "\t1\t100\t") {
		t.Errorf("second exon row %q, want a count of 1", rows[2])
	}
	if !strings.Contains(comments, "## total-fragments: 8\n") {
		t.Errorf("a fragment with one passing mate is still a fragment:\n%s", comments)
	}
}

func TestSamCountBed(t *testing.T) {
	samPath, _ := writeCountFiles(t, countSAM)
	bedPath := filepath.Join(t.TempDir(), "r.bed")
	// "1" resolves to chr1; chrZ is not in the alignment file and is written
	// as zero.
	bedText := "chr1\t100\t200\tr1\t0\t+\n" +
		"1\t300\t400\tr2\t0\t.\n" +
		"chr1\t760\t800\tr3\t0\t-\n" +
		"chrZ\t0\t100\tr4\t0\t+\n"
	if err := os.WriteFile(bedPath, []byte(bedText), 0o644); err != nil {
		t.Fatal(err)
	}
	got, _ := runSamCountCmd(t, "--bed", bedPath, samPath)
	want := "chrom\tstart\tend\tname\tscore\tstrand\tread_count\n" +
		"chr1\t100\t200\tr1\t0\t+\t5\n" +
		"1\t300\t400\tr2\t0\t.\t2\n" +
		"chr1\t760\t800\tr3\t0\t-\t1\n" +
		"chrZ\t0\t100\tr4\t0\t+\t0\n"
	if got != want {
		t.Errorf("got\n%s\nwant\n%s", got, want)
	}
	// Widened by 20, r3 reaches r7 ([700,750) ends past 740); its printed
	// coordinates do not change.
	got, _ = runSamCountCmd(t, "--bed", bedPath, "--bed-extend", "20", samPath)
	if !strings.Contains(got, "chr1\t760\t800\tr3\t0\t-\t2\n") {
		t.Errorf("--bed-extend 20:\n%s", got)
	}
	// Stranded, the unstranded r2 still matches either strand.
	got, _ = runSamCountCmd(t, "--bed", bedPath, "--library-fr", samPath)
	if !strings.Contains(got, "\tr2\t0\t.\t2\n") || !strings.Contains(got, "\tr3\t0\t-\t0\n") {
		t.Errorf("--library-fr:\n%s", got)
	}
}

func TestSamCountRefusesUnsorted(t *testing.T) {
	lines := strings.Split(strings.TrimSpace(countSAM), "\n")
	lines[3], lines[4] = lines[4], lines[3] // dup (161) now before u1 (151)
	unsorted := strings.Join(lines, "\n") + "\n"
	samPath, gtfPath := writeCountFiles(t, strings.Replace(unsorted, "SO:coordinate", "SO:unknown", 1))
	root, _ := cmdtest.NewRoot(InitCmd, "sam-count", "--gtf", gtfPath, samPath)
	root.SetErr(io.Discard)
	err := root.Execute()
	if err == nil || !strings.Contains(err.Error(), "not coordinate-sorted") {
		t.Errorf("err = %v, want a sortedness error", err)
	}

	samPath, gtfPath = writeCountFiles(t, strings.Replace(countSAM, "SO:coordinate", "SO:queryname", 1))
	root, _ = cmdtest.NewRoot(InitCmd, "sam-count", "--gtf", gtfPath, samPath)
	root.SetErr(io.Discard)
	if err := root.Execute(); err == nil || !strings.Contains(err.Error(), "not coordinate-sorted") {
		t.Errorf("SO:queryname: err = %v", err)
	}
}

// A contig in the annotation but not the alignment file is reported on
// stderr, once.
func TestSamCountWarnsAboutMissingContigs(t *testing.T) {
	samPath, gtfPath := writeCountFiles(t, countSAM)
	gtfText, _ := os.ReadFile(gtfPath)
	extra := strings.ReplaceAll(strings.ReplaceAll(string(countGTF), "chr1", "chrQ"), "\"G", "\"Q")
	if err := os.WriteFile(gtfPath, append(gtfText, extra...), 0o644); err != nil {
		t.Fatal(err)
	}
	root, out := cmdtest.NewRoot(InitCmd, "sam-count", "--gtf", gtfPath, samPath)
	var stderr bytes.Buffer
	root.SetErr(&stderr)
	if err := root.Execute(); err != nil {
		t.Fatal(err)
	}
	if !strings.Contains(stderr.String(), "chrQ") {
		t.Errorf("stderr %q does not name chrQ", stderr.String())
	}
	if !strings.Contains(out.String(), "Q1\tOne\tprotein_coding\tT1,T2\tchrQ\t100\t600\t+\t0\n") {
		t.Errorf("chrQ's genes are not written as zero:\n%s", out.String())
	}
}

// A gene with a spliced isoform, S: [100,200) [300,400), and one retaining
// its intron, R: [100,400).
const irGTF = "chr1\tt\texon\t101\t200\t.\t+\t.\tgene_id \"G\"; transcript_id \"S\";\n" +
	"chr1\tt\texon\t301\t400\t.\t+\t.\tgene_id \"G\"; transcript_id \"S\";\n" +
	"chr1\tt\texon\t101\t400\t.\t+\t.\tgene_id \"G\"; transcript_id \"R\";\n"

// The reads (0-based spans):
//
//	a      [150,190)                 in the shared exon: S and R
//	b      [190,210)                 runs into the intron: R only
//	c      [190,200) N [300,310)     S's splice: S only
//	d      [250,270)                 wholly intronic: R only
//	e      [180,200) N [350,360)     a junction S does not have: neither
//	f      [150,170) + [250,270)     read 2 intronic: the pair fits R only
//	g      [150,170) + [320,340)     both mates fit both: S and R
const irSAM = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n" +
	"a\t0\tchr1\t151\t60\t40M\t*\t0\t0\t*\t*\n" +
	"f\t99\tchr1\t151\t60\t20M\t=\t251\t120\t*\t*\n" +
	"g\t99\tchr1\t151\t60\t20M\t=\t321\t190\t*\t*\n" +
	"e\t0\tchr1\t181\t60\t20M150N10M\t*\t0\t0\t*\t*\n" +
	"b\t0\tchr1\t191\t60\t20M\t*\t0\t0\t*\t*\n" +
	"c\t0\tchr1\t191\t60\t10M100N10M\t*\t0\t0\t*\t*\n" +
	"d\t0\tchr1\t251\t60\t20M\t*\t0\t0\t*\t*\n" +
	"f\t147\tchr1\t251\t60\t20M\t=\t151\t-120\t*\t*\n" +
	"g\t147\tchr1\t321\t60\t20M\t=\t151\t-190\t*\t*\n"

func writeIR(t *testing.T, gtfText string) (samPath, gtfPath string) {
	t.Helper()
	dir := t.TempDir()
	samPath, gtfPath = filepath.Join(dir, "ir.sam"), filepath.Join(dir, "ir.gtf")
	if err := os.WriteFile(samPath, []byte(irSAM), 0o644); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(gtfPath, []byte(gtfText), 0o644); err != nil {
		t.Fatal(err)
	}
	return samPath, gtfPath
}

func TestSamCountIntronRetention(t *testing.T) {
	samPath, gtfPath := writeIR(t, irGTF)
	got, _ := runSamCountCmd(t, "--gtf", gtfPath, "--level", "transcript", samPath)
	want := "transcript_id\tgene_id\tgene_name\tchrom\tstart\tend\tstrand\tread_count\tunique_count\n" +
		"S\tG\t\tchr1\t100\t400\t+\t3\t1\n" + // a c g; c alone
		"R\tG\t\tchr1\t100\t400\t+\t5\t3\n" // a b d f g; b d f alone
	if got != want {
		t.Errorf("transcripts: got\n%s\nwant\n%s", got, want)
	}

	// The gene touches all seven; only e fits neither isoform.
	got, _ = runSamCountCmd(t, "--gtf", gtfPath, "--incompatible", samPath)
	if !strings.Contains(got, "\t+\t7\t1\n") || !strings.Contains(got, "\tread_count\tincompatible_count\n") {
		t.Errorf("gene, retained isoform annotated:\n%s", got)
	}

	// Without the retained isoform in the annotation, its evidence is
	// incompatible with the gene: b runs into the intron, f's read 2 lies in
	// it, and e's junction is wrong. d, wholly intronic, touches no exon.
	spliced := strings.SplitAfterN(irGTF, "\n", 3)
	samPath, gtfPath = writeIR(t, spliced[0]+spliced[1])
	got, _ = runSamCountCmd(t, "--gtf", gtfPath, "--incompatible", samPath)
	if !strings.Contains(got, "\t+\t6\t3\n") {
		t.Errorf("gene, spliced isoform only:\n%s", got)
	}
}

func TestSamCountIncompatibleNeedsGeneLevel(t *testing.T) {
	samPath, gtfPath := writeIR(t, irGTF)
	for _, args := range [][]string{
		{"--gtf", gtfPath, "--level", "transcript", "--incompatible", samPath},
		{"--bed", gtfPath, "--incompatible", samPath},
	} {
		root, _ := cmdtest.NewRoot(InitCmd, append([]string{"sam-count"}, args...)...)
		root.SetErr(io.Discard)
		if err := root.Execute(); err == nil || !strings.Contains(err.Error(), "--incompatible") {
			t.Errorf("%v: err = %v", args, err)
		}
	}
}

// wideFixture writes countSAM twice -- once as sample A (SM:A, chr1), once
// with the reads after p1 dropped and the contig spelled "1", with no @RG --
// plus the GTF.
func wideFixture(t *testing.T) (a, b, gtfPath string) {
	t.Helper()
	a, gtfPath = writeCountFiles(t, strings.Replace(countSAM, "@SQ\tSN:chr1\tLN:1000\n", "@SQ\tSN:chr1\tLN:1000\n@RG\tID:x\tSM:A\n", 1))
	var kept []string
	for _, line := range strings.SplitAfter(countSAM, "\n") {
		if strings.HasPrefix(line, "splA") || strings.HasPrefix(line, "r8") {
			continue
		}
		kept = append(kept, strings.ReplaceAll(line, "chr1", "1"))
	}
	b = filepath.Join(t.TempDir(), "second.sam")
	if err := os.WriteFile(b, []byte(strings.Join(kept, "")), 0o644); err != nil {
		t.Fatal(err)
	}
	return a, b, gtfPath
}

func TestSamCountWide(t *testing.T) {
	a, b, gtfPath := wideFixture(t)
	got, comments := runSamCountCmd(t, "--gtf", gtfPath, a, b)
	// Sample B drops splA (G1) and r8 (G2). Its name is its file name, since
	// it has no @RG, without its extension.
	want := "gene_id\tgene_name\tgene_type\ttranscript_ids\tchrom\tstart\tend\tstrand\tlength\tA\tsecond\n" +
		"G1\tOne\tprotein_coding\tT1,T2\tchr1\t100\t600\t+\t300\t5\t4\n" +
		"G2\tTwo\tlncRNA\tT3\tchr1\t700\t800\t-\t100\t2\t1\n"
	if got != want {
		t.Errorf("got\n%s\nwant\n%s", got, want)
	}
	for _, line := range []string{"## value: read_count\n", "## sample: A\tinput=" + a + "\ttotal-fragments=8\n",
		"## sample: second\tinput=" + b + "\ttotal-fragments=6\n"} {
		if !strings.Contains(comments, line) {
			t.Errorf("header lacks %q:\n%s", line, comments)
		}
	}
	if strings.Contains(comments, "## input:") {
		t.Errorf("a wide table names its inputs per sample, not as ## input:\n%s", comments)
	}

	got, _ = runSamCountCmd(t, "--gtf", gtfPath, "--names", "x,y", a, b)
	if !strings.Contains(got, "\tlength\tx\ty\n") {
		t.Errorf("--names x,y:\n%s", got)
	}
}

// Each sample's column is that file counted alone: same counts, and the same
// FPKM and TPM, which are per-sample (its own total, its own rates).
func TestSamCountWideColumnsMatchSingleRuns(t *testing.T) {
	a, b, gtfPath := wideFixture(t)
	single := func(path, level, col string) []string {
		got, _ := runSamCountCmd(t, "--gtf", gtfPath, "--level", level, "--fpkm", "--tpm", path)
		rows := strings.Split(strings.TrimSpace(got), "\n")
		idx := slices.Index(strings.Split(rows[0], "\t"), col)
		var out []string
		for _, r := range rows[1:] {
			out = append(out, strings.Split(r, "\t")[idx])
		}
		return out
	}
	for _, tc := range []struct{ level, value string }{
		{"gene", "read_count"}, {"gene", "fpkm"}, {"gene", "tpm"},
		{"transcript", "read_count"}, {"transcript", "unique_count"}, {"transcript", "tpm"},
		{"exon", "fpkm"},
	} {
		got, _ := runSamCountCmd(t, "--gtf", gtfPath, "--level", tc.level, "--value", tc.value, a, b)
		rows := strings.Split(strings.TrimSpace(got), "\n")
		for s, path := range []string{a, b} {
			want := single(path, tc.level, tc.value)
			for i, r := range rows[1:] {
				f := strings.Split(r, "\t")
				if cell := f[len(f)-2+s]; cell != want[i] {
					t.Errorf("%s %s sample %d row %d: wide %s, alone %s", tc.level, tc.value, s, i, cell, want[i])
				}
			}
		}
	}
}

// --value on one file asks for the wide layout too: one sample column.
func TestSamCountValueWithOneInput(t *testing.T) {
	a, _, gtfPath := wideFixture(t)
	got, _ := runSamCountCmd(t, "--gtf", gtfPath, "--value", "incompatible_count", a)
	if !strings.HasPrefix(got, "gene_id\tgene_name\tgene_type\ttranscript_ids\tchrom\tstart\tend\tstrand\tlength\tA\n") {
		t.Errorf("got\n%s", got)
	}
}

func TestSamCountWideRefusals(t *testing.T) {
	a, b, gtfPath := wideFixture(t)
	for _, tc := range []struct {
		args []string
		want string
	}{
		{[]string{"--gtf", gtfPath, a, a}, "--names"},                       // same SM twice
		{[]string{"--gtf", gtfPath, "--names", "x", a, b}, "1 names for 2"}, // too few names
		{[]string{"--gtf", gtfPath, "--fpkm", a, b}, "--value fpkm"},
		{[]string{"--gtf", gtfPath, "--value", "unique_count", a, b}, "--level transcript"},
		{[]string{"--gtf", gtfPath, "--value", "counts", a, b}, "--value must be"},
		{[]string{"--gtf", gtfPath, a, filepath.Join(t.TempDir(), "absent.bam")}, "absent.bam"},
	} {
		root, out := cmdtest.NewRoot(InitCmd, append([]string{"sam-count"}, tc.args...)...)
		root.SetErr(io.Discard)
		err := root.Execute()
		if err == nil || !strings.Contains(err.Error(), tc.want) {
			t.Errorf("%v: err = %v, want one mentioning %q", tc.args, err, tc.want)
		}
		// Refused before anything is counted or written (cobra's usage text
		// aside).
		if strings.Contains(out.String(), "gene_id\t") {
			t.Errorf("%v: wrote output before refusing:\n%s", tc.args, out.String())
		}
	}
}

func TestSamCountSampleName(t *testing.T) {
	hdr := func(lines ...string) *htsio.SamHeader { return &htsio.SamHeader{Lines: lines} }
	for _, tc := range []struct {
		h    *htsio.SamHeader
		path string
		want string
	}{
		{hdr("@RG\tID:1\tSM:NA12878", "@RG\tID:2\tSM:NA12878"), "x/run1.bam", "NA12878"}, // lanes of one sample
		{hdr("@RG\tID:1\tSM:A", "@RG\tID:2\tSM:B"), "dir/merged.bam", "merged"},          // SMs disagree
		{hdr("@HD\tVN:1.6"), "/data/s7.cram", "s7"},
		{hdr(), "s8.sam.gz", "s8"},
		{hdr(), "s9", "s9"},
	} {
		if got := sampleName(tc.h, tc.path); got != tc.want {
			t.Errorf("sampleName(%v, %s) = %q, want %q", tc.h.Lines, tc.path, got, tc.want)
		}
	}
}
