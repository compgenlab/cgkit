// Package fastxsort sorts FASTA and FASTQ records by name or by sequence,
// through an external merge sort, for the fasta-sort and fastq-sort commands.
package fastxsort

import (
	"bufio"
	"cmp"
	"compress/gzip"
	"fmt"
	"io"
	"os"
	"strconv"
	"strings"

	"github.com/compgenlab/cghts/seqio"
	"github.com/compgenlab/cghts/support/extsort"
	"github.com/compgenlab/cgkit/internal/fxout"
	"github.com/compgenlab/cgkit/internal/locator"
	"github.com/spf13/cobra"
)

// KeyLen is how many bases of sequence a record carries as its sort key.
const KeyLen = 1000

// record is one FASTA or FASTQ record (qual empty for FASTA).
type record struct {
	name, comment, seq, qual string
	arrival                  int64
	// key is the first KeyLen non-N bases, upper-cased; set only when
	// sorting by sequence.
	key string
}

// seqKey returns the first n bases of seq that are not N, upper-cased.
func seqKey(seq string, n int) string {
	var b strings.Builder
	b.Grow(min(n, len(seq)))
	for i := 0; i < len(seq) && b.Len() < n; i++ {
		c := seq[i]
		if c >= 'a' && c <= 'z' {
			c -= 'a' - 'A'
		}
		if c != 'N' {
			b.WriteByte(c)
		}
	}
	return b.String()
}

// compareNonN compares two sequences by their non-N bases, upper-cased,
// walking both as far as it takes.
func compareNonN(a, b string) int {
	i, j := 0, 0
	for {
		for i < len(a) && (a[i] == 'N' || a[i] == 'n') {
			i++
		}
		for j < len(b) && (b[j] == 'N' || b[j] == 'n') {
			j++
		}
		switch {
		case i == len(a) && j == len(b):
			return 0
		case i == len(a):
			return -1
		case j == len(b):
			return 1
		}
		x, y := a[i], b[j]
		if x >= 'a' && x <= 'z' {
			x -= 'a' - 'A'
		}
		if y >= 'a' && y <= 'z' {
			y -= 'a' - 'A'
		}
		if x != y {
			return cmp.Compare(x, y)
		}
		i++
		j++
	}
}

// compareByName orders records by name (byte order), then input order.
func compareByName(a, b *record) int {
	if c := strings.Compare(a.name, b.name); c != 0 {
		return c
	}
	return cmp.Compare(a.arrival, b.arrival)
}

// compareBySeq orders records by their sequence's non-N bases, upper-cased;
// ties by the sequence as written (so N placement and case still separate
// records deterministically), then name, then input order.
//
// The key holds only the first KeyLen of those bases, so most comparisons
// touch only the key. Keys that differ decide the order exactly as the whole
// sequences would: the key is a prefix of the whole, and a key shorter than
// KeyLen is the whole. Only when two full-length keys tie is the rest of the
// sequence read -- the "wider window" -- and then as far as it takes, so the
// order is that of the whole sequences, never of a truncation.
func compareBySeq(a, b *record) int {
	if c := strings.Compare(a.key, b.key); c != 0 {
		return c
	}
	if len(a.key) == KeyLen && len(b.key) == KeyLen {
		if c := compareNonN(a.seq, b.seq); c != 0 {
			return c
		}
	}
	if c := strings.Compare(a.seq, b.seq); c != 0 {
		return c
	}
	return compareByName(a, b)
}

// codec stores a record as one sort-run line: arrival, name, sequence,
// quality, comment. Only the comment can hold a tab, so it goes last. The key
// is not stored; it is rebuilt from the sequence when the line is read back.
func codec(bySeq bool) extsort.Codec[*record] {
	return extsort.Codec[*record]{
		Encode: func(w *bufio.Writer, r *record) {
			w.WriteString(strconv.FormatInt(r.arrival, 10))
			w.WriteByte('\t')
			w.WriteString(r.name)
			w.WriteByte('\t')
			w.WriteString(r.seq)
			w.WriteByte('\t')
			w.WriteString(r.qual)
			w.WriteByte('\t')
			w.WriteString(r.comment)
		},
		Decode: func(line string) (*record, error) {
			p := strings.SplitN(line, "\t", 5)
			if len(p) != 5 {
				return nil, fmt.Errorf("malformed line %q", line)
			}
			arrival, err := strconv.ParseInt(p[0], 10, 64)
			if err != nil {
				return nil, fmt.Errorf("malformed line %q", line)
			}
			r := &record{arrival: arrival, name: p[1], seq: p[2], qual: p[3], comment: p[4]}
			if bySeq {
				r.key = seqKey(r.seq, KeyLen)
			}
			return r, nil
		},
		Size: func(r *record) int {
			return len(r.name) + len(r.comment) + len(r.seq) + len(r.qual) + len(r.key) + 96
		},
	}
}

// SortMemHelp explains a --sort-mem default in reads, for the help of every
// command that sorts sequence records. A buffered record costs about its
// name, sequence, quality and comment plus ~96 bytes; 768M is samtools
// sort's default.
const SortMemHelp = "768M holds about 1.8 million 150 bp reads or 40,000 10 kb reads (process peak is about 1.5-2x this)"

// Opts are the flags fasta-sort and fastq-sort share.
type Opts struct {
	By      string
	SortMem string
	TmpDir  string
	Gz      bool
}

// Register adds the shared flags to cmd.
func (o *Opts) Register(cmd *cobra.Command) {
	f := cmd.Flags()
	f.StringVar(&o.By, "by", "name", "Sort by: name or seq")
	f.StringVar(&o.SortMem, "sort-mem", "768M", "Records held in memory per sort run before spilling to disk; "+SortMemHelp)
	f.StringVar(&o.TmpDir, "tmpdir", "", "Directory for sort spill files (default: the system temp directory)")
	f.BoolVar(&o.Gz, "gz", false, "Gzip-compress the output, stdout included (a name ending in .gz always is)")
}

// LongHelp describes the ordering, for both commands' Long text.
const LongHelp = `

--by name sorts by record name, in byte order (the order sam-tofastq writes
pairs in). --by seq sorts by sequence: N bases are skipped and case is
ignored, so ACNGT sorts with ACGT and acgt; the first 1000 such bases are
kept as each record's key, and when two keys tie the comparison reads on
through the rest of both sequences, so long reads are ordered by their whole
sequence. Remaining ties go by the sequence as written, then by name, then by
position in the input, so the output is always the same for the same input.

The input can be any size: records are sorted --sort-mem at a time, spilled
to gzip-compressed files in --tmpdir, and merged. The input may be gzipped,
and - reads stdin. An output whose name ends in .gz is gzip-compressed; --gz
compresses any output, stdout included.`

// Run sorts the FASTA or FASTQ file args[0] to args[1] (stdout if absent).
func Run(cmd *cobra.Command, args []string, fastq bool, o *Opts) error {
	var compare func(a, b *record) int
	switch o.By {
	case "name":
		compare = compareByName
	case "seq", "sequence":
		compare = compareBySeq
	default:
		return fmt.Errorf("--by must be name or seq, not %q", o.By)
	}
	bySeq := o.By != "name"
	memLimit, err := extsort.ParseSize(o.SortMem)
	if err != nil {
		return fmt.Errorf("--sort-mem: %w", err)
	}
	out := ""
	if len(args) > 1 {
		out = args[1]
		// Checked now, not after the sort: a remote output should not cost a
		// full pass over the input to be refused.
		if out != "-" {
			if err := locator.CheckLocalOutput("output", out); err != nil {
				return err
			}
		}
	}

	next, closeIn, err := openInput(cmd.InOrStdin(), args[0], fastq)
	if err != nil {
		return err
	}
	defer closeIn()

	s := extsort.New(compare, codec(bySeq), memLimit, o.TmpDir)
	defer s.Remove()
	var arrived int64
	for {
		r, err := next()
		if err != nil {
			return fmt.Errorf("read %s: %w", args[0], err)
		}
		if r == nil {
			break
		}
		arrived++
		r.arrival = arrived
		if bySeq {
			r.key = seqKey(r.seq, KeyLen)
		}
		if err := s.Add(r); err != nil {
			return err
		}
	}

	// Opened only now, so a failed read leaves no empty output behind.
	w, err := fxout.Open(cmd.OutOrStdout(), "output", out, fastq, o.Gz)
	if err != nil {
		return err
	}
	defer w.Close()
	if err := s.Each(func(r *record) error {
		return w.Write(r.name, r.comment, r.seq, r.qual)
	}); err != nil {
		return err
	}
	return w.Close()
}

// openInput returns a function yielding the records of path ("-" for stdin),
// nil at the end. A gzipped input is decompressed.
func openInput(stdin io.Reader, path string, fastq bool) (func() (*record, error), func(), error) {
	if locator.IsRemote(path) {
		return nil, nil, fmt.Errorf("%s: remote inputs are not supported here; FASTA/FASTQ inputs must be local", path)
	}
	type nexter interface {
		NextSeq() (seqio.SeqRecord, error)
		Close()
	}
	var rd nexter
	if path == "-" {
		br := bufio.NewReader(stdin)
		var src io.Reader = br
		if magic, err := br.Peek(2); err == nil && magic[0] == 0x1f && magic[1] == 0x8b {
			gz, err := gzip.NewReader(br)
			if err != nil {
				return nil, nil, fmt.Errorf("stdin: %w", err)
			}
			src = gz
		}
		var err error
		if fastq {
			rd, err = seqio.NewFastqReader(src)
		} else {
			rd, err = seqio.NewFastaReader(src)
		}
		if err != nil {
			return nil, nil, fmt.Errorf("stdin: %w", err)
		}
	} else {
		if _, err := os.Stat(path); err != nil {
			return nil, nil, err
		}
		var err error
		if fastq {
			rd, err = seqio.NewFastqFile(path)
		} else {
			rd, err = seqio.NewFastaFile(path)
		}
		if err != nil {
			return nil, nil, fmt.Errorf("open %s: %w", path, err)
		}
	}
	next := func() (*record, error) {
		rec, err := rd.NextSeq()
		if err == io.EOF || (err == nil && rec == nil) {
			return nil, nil
		}
		if err != nil {
			return nil, err
		}
		sq := rec.FullSeq()
		if strings.ContainsAny(rec.Name(), "\t\n") {
			return nil, fmt.Errorf("record name %q holds a tab", rec.Name())
		}
		return &record{name: rec.Name(), comment: rec.Comment(), seq: sq.Seq(), qual: sq.Qual()}, nil
	}
	return next, rd.Close, nil
}
