package samcmd

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/compgenlab/cghts/support/extsort"
	"github.com/compgenlab/cgkit/internal/cmdtest"
)

// sam-tofasta and sam-tofastq had no tests, because both wrote to os.Stdout
// where a cobra harness cannot see them. They use cmd.OutOrStdout() now.

// tofastxSAM has one forward read and one reverse-strand read. The second is
// the interesting one: a reverse-strand alignment stores the sequence against
// the reference, so emitting it verbatim would give the wrong strand of the
// original read.
const tofastxSAM = "@HD\tVN:1.6\n" +
	"@SQ\tSN:chr1\tLN:1000\n" +
	"fwd\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tBC:Z:AAAA\n" +
	"rev\t16\tchr1\t20\t60\t4M\t*\t0\t0\tAAAC\tJJJJ\tBC:Z:CCCC\n"

func tofastxInput(t *testing.T) string {
	t.Helper()
	p := filepath.Join(t.TempDir(), "in.sam")
	if err := os.WriteFile(p, []byte(tofastxSAM), 0o644); err != nil {
		t.Fatal(err)
	}
	return p
}

func TestSamToFasta(t *testing.T) {
	got := cmdtest.Run(t, InitCmd, "sam-tofasta", tofastxInput(t))
	want := ">fwd\nACGT\n" +
		// AAAC reverse-complemented back to the read's own orientation.
		">rev\nGTTT\n"
	if got != want {
		t.Errorf("sam-tofasta mismatch.\n got: %q\nwant: %q", got, want)
	}
}

func TestSamToFastq(t *testing.T) {
	got := cmdtest.Run(t, InitCmd, "sam-tofastq", tofastxInput(t))
	if !strings.Contains(got, "@fwd\nACGT\n+\nIIII\n") {
		t.Errorf("forward read wrong:\n%s", got)
	}
	// The quality string is reversed alongside the sequence, or the two no
	// longer line up base for base.
	if !strings.Contains(got, "@rev\nGTTT\n+\nJJJJ\n") {
		t.Errorf("reverse read wrong:\n%s", got)
	}
}

// --write-tag puts SAM tags in the record comment, which is how read-level metadata
// survives the conversion at all.
func TestSamToFastqTags(t *testing.T) {
	got := cmdtest.Run(t, InitCmd, "sam-tofastq", "--write-tag", "BC", tofastxInput(t))
	if !strings.Contains(got, "BC:Z:AAAA") || !strings.Contains(got, "BC:Z:CCCC") {
		t.Errorf("--write-tag BC did not reach the output:\n%s", got)
	}
}

func TestSamToFastxRefusesRemoteOutput(t *testing.T) {
	in := tofastxInput(t)
	for _, name := range []string{"sam-tofasta", "sam-tofastq"} {
		_, err := cmdtest.RunErr(InitCmd, name, in, "s3://bucket/out.fa")
		if err == nil {
			t.Errorf("%s accepted a remote output", name)
			continue
		}
		if !strings.Contains(err.Error(), "remote locator") {
			t.Errorf("%s: error %q should explain that output must be local", name, err)
		}
	}
}

func TestSamToFastxNeedsAnInput(t *testing.T) {
	for _, name := range []string{"sam-tofasta", "sam-tofastq"} {
		if _, err := cmdtest.RunErr(InitCmd, name); err == nil {
			t.Errorf("%s with no arguments returned nil", name)
		}
	}
}

func writeSAM(t *testing.T, text string) string {
	t.Helper()
	p := filepath.Join(t.TempDir(), "in.sam")
	if err := os.WriteFile(p, []byte(text), 0o644); err != nil {
		t.Fatal(err)
	}
	return p
}

// A secondary or supplementary alignment is another copy of a read already
// written (a supplementary one usually a hard-clipped piece of it), so both
// are excluded unless asked for.
func TestSamToFastqSkipsSecondaryAndSupplementary(t *testing.T) {
	in := writeSAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n"+
		"r\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n"+
		"r\t256\tchr1\t50\t0\t4M\t*\t0\t0\tACGT\tIIII\n"+
		"r\t2048\tchr1\t90\t60\t2H2M\t*\t0\t0\tGT\tII\n")
	if got := cmdtest.Run(t, InitCmd, "sam-tofastq", in); got != "@r\nACGT\n+\nIIII\n" {
		t.Errorf("default output should hold the primary alignment only:\n%q", got)
	}
	for _, tc := range []struct {
		args []string
		want int
	}{
		{[]string{"--include-secondary"}, 2},
		{[]string{"--include-supplementary"}, 2},
		{[]string{"--include-secondary", "--include-supplementary"}, 3},
		// --flag-exclude adds to the default rather than replacing it.
		{[]string{"--include-secondary", "--flag-exclude", "0x100"}, 1},
	} {
		got := cmdtest.Run(t, InitCmd, append([]string{"sam-tofastq"}, append(tc.args, in)...)...)
		if n := strings.Count(got, "@r\n"); n != tc.want {
			t.Errorf("%v: %d records, want %d", tc.args, n, tc.want)
		}
	}
}

// coordSAM is a coordinate-sorted paired input with every case the pairer
// has to get right: a close pair (p1), a pair split across references (x1,
// spilled), a mapped read whose mate is unmapped and placed beside it (u1), a
// pair whose mate is too far for the window (far), an unmapped pair at the
// end (uu), a read whose mate has MAPQ 5 (lowq: a pair unless --min-mapq
// drops the mate), a read whose mate is not in the file (orphan), and a read
// that is not paired at all (single).
const coordSAM = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:5000000\n@SQ\tSN:chr2\tLN:1000\n" +
	"p1\t99\tchr1\t10\t60\t4M\t=\t100\t94\tACGT\tIIII\n" +
	"x1\t65\tchr1\t50\t60\t4M\tchr2\t20\t0\tAAAA\tAAAA\n" +
	"u1\t73\tchr1\t60\t60\t4M\t=\t60\t0\tCCCC\tCCCC\n" +
	"u1\t133\tchr1\t60\t0\t*\t=\t60\t0\tGGGG\tGGGG\n" +
	"lowq\t65\tchr1\t70\t60\t4M\t=\t80\t0\tTTTT\tTTTT\n" +
	"lowq\t129\tchr1\t80\t5\t4M\t=\t70\t0\tCCGG\tCCGG\n" +
	"p1\t147\tchr1\t100\t60\t4M\t=\t10\t-94\tAAAC\tJJJJ\n" +
	"orphan\t65\tchr1\t200\t60\t4M\t=\t250\t0\tGATC\tNNNN\n" +
	"single\t0\tchr1\t300\t60\t4M\t*\t0\t0\tCCCC\tMMMM\n" +
	"far\t97\tchr1\t400\t60\t4M\t=\t4000000\t0\tACAC\tKKKK\n" +
	"far\t145\tchr1\t4000000\t60\t4M\t=\t400\t0\tTGTG\tLLLL\n" +
	"x1\t129\tchr2\t20\t60\t4M\tchr1\t50\t0\tTTTT\tTTTT\n" +
	"uu\t77\t*\t0\t0\t*\t*\t0\t0\tGGGA\tKKKK\n" +
	"uu\t141\t*\t0\t0\t*\t*\t0\t0\tTTTA\tLLLL\n"

// fastqRecs reads a FASTQ file into "name seq" strings, one per record.
func fastqRecs(t *testing.T, path string) []string {
	t.Helper()
	b, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	lines := strings.Split(strings.TrimSuffix(string(b), "\n"), "\n")
	var recs []string
	for i := 0; i+3 < len(lines); i += 4 {
		recs = append(recs, strings.TrimPrefix(lines[i], "@")+" "+lines[i+1])
	}
	return recs
}

func names(recs []string) []string {
	var out []string
	for _, r := range recs {
		out = append(out, strings.Fields(r)[0])
	}
	return out
}

func TestSamToFastqPairs(t *testing.T) {
	in := writeSAM(t, coordSAM)
	defer func(n int) { extsort.FanIn = n }(extsort.FanIn)
	for _, extra := range [][]string{
		nil,
		// One record per sort run, merged in one level and then in several:
		// the result must not change.
		{"--sort-mem", "1"},
		{"--sort-mem", "1", "fanin2"},
	} {
		extsort.FanIn = 64
		if slices.Contains(extra, "fanin2") {
			extsort.FanIn = 2
			extra = extra[:2]
		}
		dir, tmp := t.TempDir(), t.TempDir()
		r1, r2, se := filepath.Join(dir, "r1.fq"), filepath.Join(dir, "r2.fq"), filepath.Join(dir, "se.fq")
		args := append([]string{"sam-tofastq", "--tmpdir", tmp,
			"--R1", r1, "--R2", r2, "--singletons", se}, extra...)
		cmdtest.Run(t, InitCmd, append(args, in)...)

		got1, got2 := fastqRecs(t, r1), fastqRecs(t, r2)
		if !slices.Equal(names(got1), names(got2)) {
			t.Fatalf("%v: R1 and R2 files are out of step:\nR1 %v\nR2 %v", extra, names(got1), names(got2))
		}
		slices.Sort(got1)
		slices.Sort(got2)
		// p1's R2 and far's R2 are reverse-strand: back in read orientation.
		if want := []string{"far ACAC", "lowq TTTT", "p1 ACGT", "u1 CCCC", "uu GGGA", "x1 AAAA"}; !slices.Equal(got1, want) {
			t.Errorf("%v: R1 = %v, want %v", extra, got1, want)
		}
		if want := []string{"far CACA", "lowq CCGG", "p1 GTTT", "u1 GGGG", "uu TTTA", "x1 TTTT"}; !slices.Equal(got2, want) {
			t.Errorf("%v: R2 = %v, want %v", extra, got2, want)
		}
		if got, want := fastqRecs(t, se), []string{"orphan GATC", "single CCCC"}; !slices.Equal(slices.Sorted(slices.Values(got)), want) {
			t.Errorf("%v: singletons = %v, want %v", extra, got, want)
		}
		if left, _ := os.ReadDir(tmp); len(left) != 0 {
			t.Errorf("%v: spill files left behind in --tmpdir: %v", extra, left)
		}
	}
}

// A per-read filter that drops one mate leaves the other a singleton rather
// than putting the two files out of step. --min-mapq also drops unmapped reads
// (MAPQ 0), so u1 loses its mate and uu goes entirely.
func TestSamToFastqFilteredMate(t *testing.T) {
	in := writeSAM(t, coordSAM)
	dir := t.TempDir()
	r1, r2, se := filepath.Join(dir, "r1.fq"), filepath.Join(dir, "r2.fq"), filepath.Join(dir, "se.fq")
	cmdtest.Run(t, InitCmd, "sam-tofastq", "--min-mapq", "20", "--R1", r1, "--R2", r2, "--singletons", se, in)
	if got, want := slices.Sorted(slices.Values(names(fastqRecs(t, r1)))), []string{"far", "p1", "x1"}; !slices.Equal(got, want) {
		t.Errorf("pairs = %v, want %v", got, want)
	}
	if got, want := slices.Sorted(slices.Values(names(fastqRecs(t, se)))), []string{"lowq", "orphan", "single", "u1"}; !slices.Equal(got, want) {
		t.Errorf("singletons = %v, want %v", got, want)
	}
}

// --R1 and --R2 run separately must still line up, so the order has to be a
// function of the input alone, spills included.
func TestSamToFastqSeparateMateRunsLineUp(t *testing.T) {
	in := writeSAM(t, coordSAM)
	dir := t.TempDir()
	r1, r2 := filepath.Join(dir, "r1.fq"), filepath.Join(dir, "r2.fq")
	cmdtest.Run(t, InitCmd, "sam-tofastq", "--sort-mem", "1", "--R1", r1, in)
	cmdtest.Run(t, InitCmd, "sam-tofastq", "--sort-mem", "1", "--R2", r2, in)
	if a, b := names(fastqRecs(t, r1)), names(fastqRecs(t, r2)); !slices.Equal(a, b) || len(a) != 6 {
		t.Errorf("separate runs out of step:\nR1 %v\nR2 %v", a, b)
	}
}

func TestSamToFastaInterleaved(t *testing.T) {
	in := writeSAM(t, "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\n"+
		"a\t77\t*\t0\t0\t*\t*\t0\t0\tAAAA\tIIII\n"+
		"a\t141\t*\t0\t0\t*\t*\t0\t0\tCCCC\tIIII\n"+
		// R2 before R1: interleaving still writes R1 first.
		"b\t147\tchr1\t100\t60\t4M\t=\t10\t-94\tAAAC\tIIII\n"+
		"b\t99\tchr1\t10\t60\t4M\t=\t100\t94\tACGT\tIIII\n")
	got := cmdtest.Run(t, InitCmd, "sam-tofasta", "--interleaved", in)
	if want := ">a\nAAAA\n>a\nCCCC\n>b\nACGT\n>b\nGTTT\n"; got != want {
		t.Errorf("--interleaved:\n got %q\nwant %q", got, want)
	}
}

func TestSamToFastxPairingRefusals(t *testing.T) {
	in := writeSAM(t, coordSAM)
	out := filepath.Join(t.TempDir(), "x.fq")
	for _, tc := range []struct {
		args []string
		want string
	}{
		{[]string{"--R1", out, "--include-secondary", in}, "one record per read"},
		{[]string{"--dedup", "--include-supplementary", in}, "one record per read"},
		{[]string{"--dedup", "--interleaved", in}, "implied"},
		{[]string{"--R1", out, "--sort-mem", "lots", in}, "--sort-mem"},
		{[]string{"--R1", out, in, "other.fq"}, "drop the output argument"},
		{[]string{"--R1", out, "--R2", out, in}, "same file"},
		{[]string{"--R1", out, "--interleaved", in}, "cannot be combined with --R1/--R2"},
		{[]string{"--singletons", out, in}, "--singletons needs"},
	} {
		_, err := cmdtest.RunErr(InitCmd, append([]string{"sam-tofastq"}, tc.args...)...)
		if err == nil || !strings.Contains(err.Error(), tc.want) {
			t.Errorf("%v: got error %v, want one mentioning %q", tc.args, err, tc.want)
		}
	}
}

// Which record stands for a read, when there is more than one or no primary.
// --sort-mem 1 puts every record in its own sort run, so the choice is made
// across runs, as it would be for records far apart in a large file.
func TestSamToFastqChoosesBestRecord(t *testing.T) {
	in := writeSAM(t, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n"+
		// dup: R1 has two primary records; the first in the input wins.
		"dup\t99\tchr1\t10\t60\t4M\t=\t20\t14\tAAAA\tIIII\n"+
		"dup\t147\tchr1\t20\t60\t4M\t=\t10\t-14\tCCCC\tIIII\n"+
		// nopri: R2 has no primary, only a secondary with a sequence.
		"nopri\t67\tchr1\t30\t60\t4M\t=\t40\t0\tGGGG\tIIII\n"+
		"nopri\t387\tchr1\t40\t0\t4M\t=\t30\t0\tTTTT\tIIII\n"+
		// clip: R1's primary is hard-clipped; its whole secondary wins. Its
		// secondary with SEQ * is skipped, and its supplementary never used.
		"clip\t65\tchr1\t50\t60\t2H2M\t=\t60\t0\tGA\tII\n"+
		"clip\t321\tchr1\t55\t0\t4M\t=\t60\t0\t*\t*\n"+
		"clip\t2113\tchr1\t58\t60\t2M2H\t=\t60\t0\tAC\tII\n"+
		"clip\t129\tchr1\t60\t60\t4M\t=\t50\t0\tCATG\tIIII\n"+
		"clip\t321\tchr1\t70\t0\t4M\t=\t60\t0\tACGA\tJJJJ\n"+
		"dup\t99\tchr1\t900\t60\t4M\t=\t20\t14\tAAAT\tIIII\n")
	dir := t.TempDir()
	r1, r2 := filepath.Join(dir, "r1.fq"), filepath.Join(dir, "r2.fq")
	out := cmdtest.Run(t, InitCmd, "sam-tofastq", "--sort-mem", "1", "--tmpdir", dir, "--R1", r1, "--R2", r2, in)
	if got, want := fastqRecs(t, r1), []string{"clip ACGA", "dup AAAA", "nopri GGGG"}; !slices.Equal(got, want) {
		t.Errorf("R1 = %v, want %v", got, want)
	}
	if got, want := fastqRecs(t, r2), []string{"clip CATG", "dup GGGG", "nopri TTTT"}; !slices.Equal(got, want) {
		t.Errorf("R2 = %v, want %v", got, want)
	}
	for _, msg := range []string{"1 record(s) with no sequence", "1 duplicate primary", "2 read(s) had no whole primary"} {
		if !strings.Contains(out, msg) {
			t.Errorf("stderr should report %q:\n%s", msg, out)
		}
	}
}

// Nanopore-length reads go through the sort runs intact, sequence and
// quality, and a read larger than --sort-mem still sorts (one record a run).
func TestSamToFastqLongReads(t *testing.T) {
	var b strings.Builder
	b.WriteString("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:10000000\n")
	want := map[string]string{}
	for i, n := range []int{10_000, 50_000, 250_000} {
		seq := strings.Repeat("ACGTTGCA", n/8)
		qual := strings.Repeat("5", n)
		name := fmt.Sprintf("long%d", i)
		// Every read twice: the second, a secondary, must lose to the first.
		fmt.Fprintf(&b, "%s\t0\tchr1\t%d\t60\t%dM\t*\t0\t0\t%s\t%s\tRG:Z:x\n", name, 100+i, n, seq, qual)
		fmt.Fprintf(&b, "%s\t256\tchr1\t%d\t0\t%dM\t*\t0\t0\t%s\t%s\n", name, 5000+i, n, seq, qual)
		want[name] = seq
	}
	in := writeSAM(t, b.String())
	out := filepath.Join(t.TempDir(), "out.fq")
	cmdtest.Run(t, InitCmd, "sam-tofastq", "--dedup", "--write-tag", "RG", "--sort-mem", "64K", "--tmpdir", t.TempDir(), in, out)
	raw, err := os.ReadFile(out)
	if err != nil {
		t.Fatal(err)
	}
	lines := strings.Split(strings.TrimSuffix(string(raw), "\n"), "\n")
	if len(lines) != 12 {
		t.Fatalf("want 3 records, got %d lines", len(lines))
	}
	for i := 0; i < 12; i += 4 {
		name, _, _ := strings.Cut(strings.TrimPrefix(lines[i], "@"), " ")
		name, _, _ = strings.Cut(name, "\t")
		if lines[i+1] != want[name] || len(lines[i+3]) != len(want[name]) || !strings.Contains(lines[i], "RG:Z:x") {
			t.Errorf("%s: read did not survive the sort (seq %d, qual %d bases)", name, len(lines[i+1]), len(lines[i+3]))
		}
	}
}

// Streaming output skips a record with no sequence rather than writing "*".
func TestSamToFastqSkipsMissingSequence(t *testing.T) {
	in := writeSAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n"+
		"a\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n"+
		"a\t256\tchr1\t50\t0\t4M\t*\t0\t0\t*\t*\n")
	got := cmdtest.Run(t, InitCmd, "sam-tofastq", "--include-secondary", in)
	if !strings.HasPrefix(got, "@a\nACGT\n+\nIIII\n") || strings.Contains(got, "\n*\n") {
		t.Errorf("SEQ * should be skipped:\n%s", got)
	}
}

func TestSamToFastaDedup(t *testing.T) {
	in := writeSAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n"+
		"b\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n"+
		"a\t0\tchr1\t20\t60\t4M\t*\t0\t0\tCCCC\tIIII\n"+
		"b\t0\tchr1\t30\t60\t4M\t*\t0\t0\tACGA\tIIII\n"+
		"a\t256\tchr1\t40\t0\t4M\t*\t0\t0\tCCCC\tIIII\n")
	got := cmdtest.Run(t, InitCmd, "sam-tofasta", "--dedup", in)
	if want := ">a\nCCCC\n>b\nACGT\n"; !strings.HasPrefix(got, want) {
		t.Errorf("--dedup:\n got %q\nwant prefix %q", got, want)
	}
}

// --region used to be registered and then ignored, returning every read.
func TestSamToFastqRegion(t *testing.T) {
	all := cmdtest.Run(t, InitCmd, "sam-tofastq", "testdata/test.bam")
	sub := cmdtest.Run(t, InitCmd, "sam-tofastq", "--region", "chr1:1-1000", "testdata/test.bam")
	if n, m := strings.Count(all, "\n+\n"), strings.Count(sub, "\n+\n"); m == 0 || m >= n {
		t.Errorf("--region should select a non-empty subset: %d of %d reads", m, n)
	}
}

func isGzip(b []byte) bool { return len(b) > 2 && b[0] == 0x1f && b[1] == 0x8b }

// Output is compressed when its name ends in .gz, or for any output, stdout
// included, with --gz; and only then.
func TestSamToFastqGzipOutput(t *testing.T) {
	in := tofastxInput(t)
	dir := t.TempDir()
	read := func(p string) []byte {
		b, err := os.ReadFile(p)
		if err != nil {
			t.Fatal(err)
		}
		return b
	}
	gunzip := func(b []byte) string {
		zr, err := gzip.NewReader(bytes.NewReader(b))
		if err != nil {
			t.Fatal(err)
		}
		out, err := io.ReadAll(zr)
		if err != nil {
			t.Fatal(err)
		}
		return string(out)
	}
	want := "@fwd\nACGT\n+\nIIII\n@rev\nGTTT\n+\nJJJJ\n"

	for _, tc := range []struct {
		name string
		gz   bool
		args []string
	}{
		{"plain.fq", false, nil},
		{"named.fq.gz", true, nil},
		{"flagged.fq", true, []string{"--gz"}},
		{"both.fq.gz", true, []string{"--gz"}}, // not compressed twice
	} {
		p := filepath.Join(dir, tc.name)
		cmdtest.Run(t, InitCmd, append(append([]string{"sam-tofastq"}, tc.args...), in, p)...)
		b := read(p)
		if isGzip(b) != tc.gz {
			t.Errorf("%s %v: gzip = %v, want %v", tc.name, tc.args, isGzip(b), tc.gz)
			continue
		}
		got := string(b)
		if tc.gz {
			got = gunzip(b)
		}
		if got != want {
			t.Errorf("%s %v: content %q, want %q", tc.name, tc.args, got, want)
		}
	}

	if out := []byte(cmdtest.Run(t, InitCmd, "sam-tofastq", "--gz", in)); !isGzip(out) || gunzip(out) != want {
		t.Errorf("--gz to stdout should be gzip of the reads")
	}

	// Pairing writes every output through the same path.
	r1, r2, se := filepath.Join(dir, "r1.fq"), filepath.Join(dir, "r2.fq.gz"), filepath.Join(dir, "se.fq")
	cmdtest.Run(t, InitCmd, "sam-tofastq", "--gz", "--R1", r1, "--R2", r2, "--singletons", se, writeSAM(t, coordSAM))
	for _, p := range []string{r1, r2, se} {
		if !isGzip(read(p)) {
			t.Errorf("%s: --gz output not compressed", filepath.Base(p))
		}
	}
}

// A fragment survives a sort run exactly: a long read's line, the flag bits,
// and a comment with tabs in it.
func TestFragmentCodecRoundTrip(t *testing.T) {
	for _, want := range []*fragment{
		{name: "a", mate: 1, arrival: 1, seq: strings.Repeat("ACGT", 50_000), qual: strings.Repeat("5", 200_000), comment: "RG:Z:x\tBC:Z:AC"},
		{name: "a b", mate: 2, secondary: true, clipped: true, arrival: 1 << 40, seq: "GG", qual: "II"},
		{name: "c", mate: 0, clipped: true, arrival: 3},
	} {
		var b bytes.Buffer
		w := bufio.NewWriter(&b)
		fragmentCodec.Encode(w, want)
		w.Flush()
		if strings.Contains(b.String(), "\n") {
			t.Fatalf("%s: encoding holds a newline", want.name)
		}
		got, err := fragmentCodec.Decode(b.String())
		if err != nil || *got != *want {
			t.Errorf("round trip: got %+v, %v; want %+v", got, err, want)
		}
	}
}

// When every read has its mate there is nothing for --singletons, and no file
// is created for it -- an empty one would read as a sample with no orphans
// rather than as nothing to write.
func TestSamToFastqNoSingletonsNoFile(t *testing.T) {
	const allPaired = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n" +
		"a\t99\tchr1\t100\t60\t4M\t=\t200\t104\tACGT\tIIII\n" +
		"b\t99\tchr1\t150\t60\t4M\t=\t250\t104\tCCCC\tIIII\n" +
		"a\t147\tchr1\t200\t60\t4M\t=\t100\t-104\tAAAA\tIIII\n" +
		"b\t147\tchr1\t250\t60\t4M\t=\t150\t-104\tGGGG\tIIII\n"
	in := writeSAM(t, allPaired)
	dir := t.TempDir()
	r1, r2, se := filepath.Join(dir, "r1.fq"), filepath.Join(dir, "r2.fq"), filepath.Join(dir, "se.fq")
	root, _ := cmdtest.NewRoot(InitCmd, "sam-tofastq", "--R1", r1, "--R2", r2, "--singletons", se, in)
	var stderr bytes.Buffer
	root.SetErr(&stderr)
	if err := root.Execute(); err != nil {
		t.Fatal(err)
	}
	if got := names(fastqRecs(t, r1)); !slices.Equal(got, []string{"a", "b"}) {
		t.Errorf("R1 = %v, want [a b]", got)
	}
	if _, err := os.Stat(se); !os.IsNotExist(err) {
		t.Errorf("--singletons file exists with no singletons (stat err %v)", err)
	}
	if !strings.Contains(stderr.String(), "was not written") {
		t.Errorf("stderr does not say the singletons file was not written: %q", stderr.String())
	}
}
