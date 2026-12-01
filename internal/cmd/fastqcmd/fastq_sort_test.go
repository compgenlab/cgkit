package fastqcmd

import (
	"bytes"
	"compress/gzip"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/compgenlab/cgkit/internal/cmdtest"
	"github.com/compgenlab/cgkit/internal/extsort"
)

const sortFQ = "@r3 c3\nGGGG\n+\nIIII\n" +
	"@r1\nACGT\n+\nJJJJ\n" +
	"@r10\nNACGA\n+\nKKKKK\n" +
	"@r2 x\tRG:Z:a\nacgt\n+\nLLLL\n"

func writeFile(t *testing.T, name, body string) string {
	t.Helper()
	p := filepath.Join(t.TempDir(), name)
	if err := os.WriteFile(p, []byte(body), 0o644); err != nil {
		t.Fatal(err)
	}
	return p
}

func headers(fq string) []string {
	var out []string
	for i, l := range strings.Split(strings.TrimSuffix(fq, "\n"), "\n") {
		if i%4 == 0 {
			out = append(out, l)
		}
	}
	return out
}

func TestFastqSort(t *testing.T) {
	in := writeFile(t, "in.fq", sortFQ)
	byName := cmdtest.Run(t, InitCmd, "fastq-sort", in)
	// Byte order: r1 < r10 < r2 < r3. Records are written whole: comment,
	// tabs in it, and quality.
	if want := "@r1\nACGT\n+\nJJJJ\n@r10\nNACGA\n+\nKKKKK\n@r2 x\tRG:Z:a\nacgt\n+\nLLLL\n@r3 c3\nGGGG\n+\nIIII\n"; byName != want {
		t.Errorf("--by name:\n got %q\nwant %q", byName, want)
	}
	// By non-N, case-folded sequence: ACGA (r10) < ACGT (r1, then acgt r2,
	// tie broken by the sequence as written) < GGGG.
	bySeq := cmdtest.Run(t, InitCmd, "fastq-sort", "--by", "seq", in)
	if got, want := headers(bySeq), []string{"@r10", "@r1", "@r2 x\tRG:Z:a", "@r3 c3"}; !slices.Equal(got, want) {
		t.Errorf("--by seq: %q, want %q", got, want)
	}
}

// Spilling, and merging in levels, changes nothing about the output.
func TestFastqSortSpills(t *testing.T) {
	var b strings.Builder
	for i := range 500 {
		fmt.Fprintf(&b, "@read%d\n%s\n+\n%s\n", (i*7919)%500, strings.Repeat("ACGTN"[i%5:i%5+1], 50+i%13), strings.Repeat("I", 50+i%13))
	}
	in := writeFile(t, "in.fq", b.String())
	defer func(n int) { extsort.FanIn = n }(extsort.FanIn)
	for _, by := range []string{"name", "seq"} {
		extsort.FanIn = 64
		want := cmdtest.Run(t, InitCmd, "fastq-sort", "--by", by, in)
		extsort.FanIn = 3
		tmp := t.TempDir()
		got := cmdtest.Run(t, InitCmd, "fastq-sort", "--by", by, "--sort-mem", "2K", "--tmpdir", tmp, in)
		if got != want {
			t.Errorf("--by %s: spilled output differs from in-memory output", by)
		}
		if left, _ := os.ReadDir(tmp); len(left) != 0 {
			t.Errorf("--by %s: spill files left behind: %v", by, left)
		}
	}
}

func TestFastqSortGzip(t *testing.T) {
	var gzIn bytes.Buffer
	zw := gzip.NewWriter(&gzIn)
	zw.Write([]byte(sortFQ))
	zw.Close()
	in := writeFile(t, "in.fq.gz", gzIn.String())
	plain := cmdtest.Run(t, InitCmd, "fastq-sort", writeFile(t, "in.fq", sortFQ))
	if got := cmdtest.Run(t, InitCmd, "fastq-sort", in); got != plain {
		t.Errorf("gzipped input sorted differently:\n%q", got)
	}
	out := filepath.Join(t.TempDir(), "out.fq")
	cmdtest.Run(t, InitCmd, "fastq-sort", "--gz", in, out)
	raw, _ := os.ReadFile(out)
	zr, err := gzip.NewReader(bytes.NewReader(raw))
	if err != nil {
		t.Fatalf("--gz output is not gzip: %v", err)
	}
	if got, _ := io.ReadAll(zr); string(got) != plain {
		t.Errorf("--gz output decompresses to %q", got)
	}
}

func TestFastqSortRefusals(t *testing.T) {
	in := writeFile(t, "in.fq", sortFQ)
	for _, tc := range []struct {
		args []string
		want string
	}{
		{[]string{"--by", "length", in}, "--by must be"},
		{[]string{"--sort-mem", "lots", in}, "--sort-mem"},
		{[]string{in, "s3://bucket/out.fq"}, "remote locator"},
		{[]string{"s3://bucket/in.fq"}, "must be local"},
		{[]string{filepath.Join(t.TempDir(), "missing.fq")}, "no such file"},
	} {
		_, err := cmdtest.RunErr(InitCmd, append([]string{"fastq-sort"}, tc.args...)...)
		if err == nil || !strings.Contains(err.Error(), tc.want) {
			t.Errorf("%v: got %v, want an error mentioning %q", tc.args, err, tc.want)
		}
	}
}

func TestFastqSortStdin(t *testing.T) {
	want := cmdtest.Run(t, InitCmd, "fastq-sort", "--by", "seq", writeFile(t, "in.fq", sortFQ))
	root, buf := cmdtest.NewRoot(InitCmd, "fastq-sort", "--by", "seq", "-")
	root.SetIn(strings.NewReader(sortFQ))
	if err := root.Execute(); err != nil {
		t.Fatal(err)
	}
	if buf.String() != want {
		t.Errorf("stdin sorted differently:\n%q", buf.String())
	}
}
