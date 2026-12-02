package fastxsort

import (
	"cmp"
	"math/rand/v2"
	"strings"
	"testing"
)

// fullKey is the definition compareBySeq's first key implements: the whole
// sequence without Ns, upper-cased.
func fullKey(s string) string {
	return strings.ToUpper(strings.NewReplacer("N", "", "n", "").Replace(s))
}

func newRec(seq string, arrival int64) *record {
	return &record{name: "r", seq: seq, arrival: arrival, key: seqKey(seq, KeyLen)}
}

func sign(n int) int { return cmp.Compare(n, 0) }

// compareBySeq must order exactly as comparing whole non-N sequences would,
// although it keeps only the first KeyLen of those bases. Sequences are built
// to share long prefixes and straddle KeyLen, where a truncated key would tie
// and only the rescan can tell them apart.
func TestCompareBySeqMatchesWholeSequence(t *testing.T) {
	r := rand.New(rand.NewPCG(3, 4))
	base := func(n int) string {
		var b strings.Builder
		for range n {
			b.WriteByte("ACGTNacgtn"[r.IntN(10)])
		}
		return b.String()
	}
	prefix := base(KeyLen + 200)
	var seqs []string
	for range 400 {
		// Share a random-length slice of the prefix, then diverge, at
		// lengths around KeyLen non-N bases.
		cut := KeyLen - 50 + r.IntN(300)
		seqs = append(seqs, prefix[:min(cut, len(prefix))]+base(r.IntN(30)))
	}
	seqs = append(seqs, "", "NNNN", "acgt", "ACGT", "ACNGT", prefix, prefix+"A", prefix+"N")
	for i, a := range seqs {
		for j, b := range seqs {
			want := strings.Compare(fullKey(a), fullKey(b))
			got := compareBySeq(newRec(a, 1), newRec(b, 2))
			if want != 0 && sign(got) != want {
				t.Fatalf("seq %d vs %d: compareBySeq = %d, whole-sequence order = %d", i, j, got, want)
			}
			if want == 0 && got == 0 && i != j {
				t.Fatalf("seq %d vs %d: distinct records compared equal; the order is not total", i, j)
			}
		}
	}
}

// Two long reads equal for their first 1000 non-N bases are still ordered by
// what follows, even when Ns shift where that 1000th base falls.
func TestCompareBySeqRescansPastTheKey(t *testing.T) {
	same := strings.Repeat("ACGT", KeyLen/4)
	a := newRec(same+"C"+strings.Repeat("A", 5000), 1)
	b := newRec("NN"+same[:500]+"nnn"+same[500:]+"G", 2)
	if a.key != b.key {
		t.Fatal("test setup: keys should tie")
	}
	if compareBySeq(a, b) >= 0 || compareBySeq(b, a) <= 0 {
		t.Error("…C… should sort before …G… once the keys tie")
	}
}

// N bases are skipped and case folded; what remains equal is ordered by the
// sequence as written, then name, then input order.
func TestCompareBySeqTies(t *testing.T) {
	recs := []*record{
		{name: "b", seq: "ACGT", arrival: 1},
		{name: "a", seq: "ACGT", arrival: 2},
		{name: "a", seq: "ACGT", arrival: 3},
		{name: "z", seq: "ACNGT", arrival: 4},
		{name: "y", seq: "acgt", arrival: 5},
	}
	for _, r := range recs {
		r.key = seqKey(r.seq, KeyLen)
	}
	for i := 0; i+1 < len(recs); i++ {
		for j := i + 1; j < len(recs); j++ {
			if c := compareBySeq(recs[i], recs[j]); c == 0 {
				t.Errorf("records %d and %d compare equal", i, j)
			}
		}
	}
	// "ACGT" < "ACNGT" < "acgt" as written (byte order: C < N, upper < lower).
	if compareBySeq(recs[0], recs[3]) >= 0 || compareBySeq(recs[3], recs[4]) >= 0 {
		t.Error("ties on the non-N key should go by the sequence as written")
	}
	if compareBySeq(recs[1], recs[0]) >= 0 || compareBySeq(recs[1], recs[2]) >= 0 {
		t.Error("equal sequences should go by name, then input order")
	}
}

func TestSeqKey(t *testing.T) {
	for in, want := range map[string]string{"": "", "NNN": "", "aCnGt": "ACGT", "ACGTN": "ACGT"} {
		if got := seqKey(in, KeyLen); got != want {
			t.Errorf("seqKey(%q) = %q, want %q", in, got, want)
		}
	}
	if got := seqKey("NN"+strings.Repeat("a", 2000), KeyLen); got != strings.Repeat("A", KeyLen) {
		t.Errorf("key should be %d bases, got %d", KeyLen, len(got))
	}
}
