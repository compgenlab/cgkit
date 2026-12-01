package samcmd

import (
	"os"
	"path/filepath"
	"strings"
	"testing"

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

const pairedSAM = "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\n" +
	"p1\t99\tchr1\t10\t60\t4M\t=\t100\t94\tACGT\tIIII\n" +
	"p1\t147\tchr1\t100\t60\t4M\t=\t10\t-94\tAAAC\tJJJJ\n" +
	"p2\t77\t*\t0\t0\t*\t*\t0\t0\tGGGG\tKKKK\n" +
	"p2\t141\t*\t0\t0\t*\t*\t0\t0\tTTTT\tLLLL\n" +
	"single\t0\tchr1\t300\t60\t4M\t*\t0\t0\tCCCC\tMMMM\n"

func TestSamToFastxMateSelection(t *testing.T) {
	in := writeSAM(t, pairedSAM)
	if got, want := cmdtest.Run(t, InitCmd, "sam-tofastq", "--R1", in), "@p1\nACGT\n+\nIIII\n@p2\nGGGG\n+\nKKKK\n"; got != want {
		t.Errorf("--R1:\n got %q\nwant %q", got, want)
	}
	// p1's R2 is reverse-strand: written back in the read's own orientation.
	if got, want := cmdtest.Run(t, InitCmd, "sam-tofasta", "--R2", in), ">p1\nGTTT\n>p2\nTTTT\n"; got != want {
		t.Errorf("--R2:\n got %q\nwant %q", got, want)
	}
	if _, err := cmdtest.RunErr(InitCmd, "sam-tofastq", "--R1", "--R2", in); err == nil {
		t.Error("--R1 with --R2 was accepted")
	}
}

// R1 and R2 files pair up only if both runs keep the same pairs in the same
// order; these inputs and filters would break that silently.
func TestSamToFastxMateSelectionRefusals(t *testing.T) {
	named := writeSAM(t, pairedSAM)
	coord := writeSAM(t, strings.Replace(pairedSAM, "SO:queryname", "SO:coordinate", 1))
	for _, tc := range []struct {
		args []string
		want string
	}{
		{[]string{"--R1", coord}, "coordinate-sorted"},
		{[]string{"--R2", "--min-mapq", "20", named}, "--min-mapq"},
		{[]string{"--R1", "--ref", "chr1", named}, "--ref"},
		{[]string{"--R1", "--region", "chr1:1-100", named}, "--region"},
	} {
		_, err := cmdtest.RunErr(InitCmd, append([]string{"sam-tofastq"}, tc.args...)...)
		if err == nil || !strings.Contains(err.Error(), tc.want) {
			t.Errorf("%v: got error %v, want one mentioning %q", tc.args, err, tc.want)
		}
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
