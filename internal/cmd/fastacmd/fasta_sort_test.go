package fastacmd

import (
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/compgenlab/cgkit/internal/cmdtest"
)

// FASTA records are read across wrapped lines and written unwrapped; long
// sequences sort by their whole sequence.
func TestFastaSort(t *testing.T) {
	long := strings.Repeat("ACGT", 2000)
	in := filepath.Join(t.TempDir(), "in.fa")
	body := ">chrB desc b\n" + long[:60] + "\n" + long[60:] + "G\n" +
		">chrA\nTTTT\nTT\n" +
		">chrC\n" + long + "C\n"
	if err := os.WriteFile(in, []byte(body), 0o644); err != nil {
		t.Fatal(err)
	}
	if got, want := cmdtest.Run(t, InitCmd, "fasta-sort", in), ">chrA\nTTTTTT\n>chrB desc b\n"+long+"G\n>chrC\n"+long+"C\n"; got != want {
		t.Errorf("--by name: got %d bytes, want %d", len(got), len(want))
	}
	// chrC and chrB agree for 8000 bases and differ only at the last one.
	got := cmdtest.Run(t, InitCmd, "fasta-sort", "--by", "seq", "--sort-mem", "1", in)
	var names []string
	for _, l := range strings.Split(got, "\n") {
		if strings.HasPrefix(l, ">") {
			names = append(names, l)
		}
	}
	if want := []string{">chrC", ">chrB desc b", ">chrA"}; strings.Join(names, "|") != strings.Join(want, "|") {
		t.Errorf("--by seq: %q, want %q", names, want)
	}
}
