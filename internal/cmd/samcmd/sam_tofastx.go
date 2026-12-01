package samcmd

import (
	"fmt"
	"strings"

	"github.com/compgenlab/cghts/htsio"
	_ "github.com/compgenlab/cghts/htsio/bam"
	_ "github.com/compgenlab/cghts/htsio/cram"
	_ "github.com/compgenlab/cghts/htsio/sam"
	"io"

	"github.com/compgenlab/cghts/seqio"
	"github.com/compgenlab/cghts/support/sequtils"
	"github.com/compgenlab/cghts/support/stringutils"
	"github.com/compgenlab/cgkit/internal/locator"
	"github.com/spf13/cobra"
)

var samToFastaCmd = &cobra.Command{
	GroupID:     "samcmd",
	Annotations: map[string]string{"since": "v0.1.0"},
	Use:         "sam-tofasta <input.bam> [output]",
	Short:       "Convert SAM/BAM/CRAM reads to FASTA",
	Long:        "Write SAM/BAM/CRAM reads to FASTA. Output file is optional; defaults to stdout." + samToFastxLongNotes,
	Args:        cobra.RangeArgs(1, 2),
	RunE: func(cmd *cobra.Command, args []string) error {
		return runSamToFastx(cmd, args, false, &samToFastaOpts)
	},
}

var samToFastqCmd = &cobra.Command{
	GroupID:     "samcmd",
	Annotations: map[string]string{"since": "v0.1.0"},
	Use:         "sam-tofastq <input.bam> [output]",
	Short:       "Convert SAM/BAM/CRAM reads to FASTQ",
	Long:        "Write SAM/BAM/CRAM reads to FASTQ. Output file is optional; defaults to stdout." + samToFastxLongNotes,
	Args:        cobra.RangeArgs(1, 2),
	RunE: func(cmd *cobra.Command, args []string) error {
		return runSamToFastx(cmd, args, true, &samToFastqOpts)
	},
}

const samToFastxLongNotes = `

Only primary alignments are written by default, so each read appears once.
A secondary alignment (flag 0x100) is an alternative placement of a read
already written; a supplementary one (0x800) is another piece of a chimeric
read, usually hard-clipped to that piece. --include-secondary and
--include-supplementary write them too. --flag-exclude adds to this default.

Paired reads. --R1 FILE and --R2 FILE write the first and second read of each
pair to their own files, in matching order; --interleaved writes each pair as
R1 then R2 to the one output. The input does not need to be sorted by name:
mates are matched in a single pass, holding a read in memory only while its
mate is close ahead (--pair-window) and spilling the rest to temporary files
(--tmpdir) that are paired at the end. A coordinate-sorted input spills only
pairs whose mates align far apart; a name-sorted one spills almost nothing.
A read whose mate is absent (filtered out, or not in the input) and a read
that is not paired at all go to --singletons FILE, or are dropped with a count
on stderr. --R1 and --R2 may also be given alone, one run each: the order is
a function of the input, so two runs still line up. Read names are written
unchanged, without /1 or /2.

  sam-tofastq in.bam --R1 reads_R1.fastq.gz --R2 reads_R2.fastq.gz
  sam-tofastq --interleaved in.bam | bwa mem -p ref.fa -`

// samToFastxOpts holds one command's flags; sam-tofasta and sam-tofastq each
// have their own, since cobra binds a flag to a variable per command.
type samToFastxOpts struct {
	reader    samReaderFlags
	writeTags []string

	includeSecondary, includeSupplementary bool

	r1Path, r2Path, singlesPath string
	interleaved                 bool
	pairWindow, maxBuffered     int
	tmpDir                      string
}

// flagExclude returns --flag-exclude plus the secondary/supplementary bits
// not asked for with --include-*.
func (o *samToFastxOpts) flagExclude() int {
	ex := o.reader.flagExclude
	if !o.includeSecondary {
		ex |= 0x100
	}
	if !o.includeSupplementary {
		ex |= 0x800
	}
	return ex
}

func (o *samToFastxOpts) paired() bool {
	return o.r1Path != "" || o.r2Path != "" || o.interleaved
}

// checkPairing refuses the flag combinations a paired run cannot honour.
func (o *samToFastxOpts) checkPairing(args []string) error {
	if !o.paired() {
		if o.singlesPath != "" {
			return fmt.Errorf("--singletons needs --R1, --R2 or --interleaved")
		}
		return nil
	}
	split := o.r1Path != "" || o.r2Path != ""
	switch {
	case split && o.interleaved:
		return fmt.Errorf("--interleaved writes both mates to one output; it cannot be combined with --R1/--R2")
	case split && len(args) > 1:
		return fmt.Errorf("with --R1/--R2 the reads go to those files; drop the output argument %q", args[1])
	case o.r1Path != "" && o.r1Path == o.r2Path:
		return fmt.Errorf("--R1 and --R2 name the same file; use --interleaved for one output")
	case o.includeSecondary || o.includeSupplementary:
		return fmt.Errorf("pairing needs one record per mate; it cannot be combined with --include-secondary or --include-supplementary")
	case o.pairWindow < 0 || o.maxBuffered < 1:
		return fmt.Errorf("--pair-window must be ≥ 0 and --max-buffered ≥ 1")
	}
	return nil
}

// headerSortOrder returns the @HD SO value, or "" when there is none.
func headerSortOrder(header *htsio.SamHeader) string {
	if header == nil {
		return ""
	}
	for _, line := range header.Lines {
		if !strings.HasPrefix(line, "@HD\t") {
			continue
		}
		for _, field := range strings.Split(line, "\t")[1:] {
			if v, ok := strings.CutPrefix(field, "SO:"); ok {
				return v
			}
		}
	}
	return ""
}

// fxWriter writes fragments as FASTA or FASTQ.
type fxWriter struct {
	fa *seqio.FastaWriter
	fq *seqio.FastqWriter
}

func (w *fxWriter) write(f *fragment) error {
	if w.fq != nil {
		if err := w.fq.WriteRecord(f.name, f.comment, f.seq, f.qual); err != nil {
			return fmt.Errorf("write FASTQ: %w", err)
		}
		return nil
	}
	if err := w.fa.WriteRecord(f.name, f.comment, f.seq); err != nil {
		return fmt.Errorf("write FASTA: %w", err)
	}
	return nil
}

// close flushes the output and writes any gzip trailer, so its error is the
// one that says whether the file is whole.
func (w *fxWriter) close() error {
	if w.fq != nil {
		return w.fq.Close()
	}
	return w.fa.Close()
}

// openFx opens path for writing, or stdout for "" or "-".
func openFx(stdout io.Writer, what, path string, fastq bool) (*fxWriter, error) {
	if path == "" || path == "-" {
		if fastq {
			return &fxWriter{fq: seqio.NewFastqWriter(stdout)}, nil
		}
		return &fxWriter{fa: seqio.NewFastaWriter(stdout)}, nil
	}
	if err := locator.CheckLocalOutput(what, path); err != nil {
		return nil, err
	}
	if fastq {
		w, err := seqio.OpenFastqWriter(path)
		if err != nil {
			return nil, fmt.Errorf("open %s: %w", what, err)
		}
		return &fxWriter{fq: w}, nil
	}
	w, err := seqio.OpenFastaWriter(path)
	if err != nil {
		return nil, fmt.Errorf("open %s: %w", what, err)
	}
	return &fxWriter{fa: w}, nil
}

// toFragment turns a record back into the read as sequenced: a reverse-strand
// alignment stores the reverse complement, so it is flipped back, quality
// reversed alongside so the two still line up base for base.
func toFragment(rec *htsio.SamRecord, tags []string) *fragment {
	seq, qual := rec.Seq, rec.Qual
	if rec.IsReverse() {
		seq = sequtils.ReverseComplement(seq)
		qual = stringutils.ReverseString(qual)
	}
	return &fragment{
		name:    rec.ReadName,
		comment: buildTagComment(rec, tags),
		seq:     seq,
		qual:    qual,
		mate:    mateOf(rec.Flag),
	}
}

// runSamToFastx converts SAM/BAM/CRAM reads to FASTA (fastq=false) or FASTQ
// (fastq=true), either one read at a time or, with --R1/--R2/--interleaved,
// as matched pairs.
func runSamToFastx(cmd *cobra.Command, args []string, fastq bool, o *samToFastxOpts) error {
	if err := o.checkPairing(args); err != nil {
		return err
	}
	opts, err := o.reader.buildReaderOpts()
	if err != nil {
		return err
	}
	opts.FlagFilter(o.flagExclude())
	tags := normalizeTags(o.writeTags)

	reader, err := htsio.OpenSamReader(cmd.Context(), args[0], opts)
	if err != nil {
		return err
	}
	defer reader.Close()
	header, err := reader.Header()
	if err != nil {
		return fmt.Errorf("read header: %w", err)
	}

	// Before any output is opened, so a bad region leaves no empty file behind.
	records, err := o.reader.records(reader)
	if err != nil {
		return err
	}

	// Every writer is closed exactly once, and the first close error is the
	// one returned: a close is where a full disk shows up.
	var writers []*fxWriter
	open := func(what, path string) (*fxWriter, error) {
		w, err := openFx(cmd.OutOrStdout(), what, path, fastq)
		if err == nil {
			writers = append(writers, w)
		}
		return w, err
	}
	closeAll := func() error {
		var first error
		for _, w := range writers {
			if err := w.close(); err != nil && first == nil {
				first = err
			}
		}
		writers = nil
		return first
	}
	defer closeAll()

	if !o.paired() {
		out := ""
		if len(args) > 1 {
			out = args[1]
		}
		w, err := open("output", out)
		if err != nil {
			return err
		}
		for rec, err := range records {
			if err != nil {
				return err
			}
			if err := w.write(toFragment(rec, tags)); err != nil {
				return err
			}
		}
		return closeAll()
	}

	var r1w, r2w, singles *fxWriter
	if o.interleaved {
		out := ""
		if len(args) > 1 {
			out = args[1]
		}
		if r1w, err = open("output", out); err != nil {
			return err
		}
		r2w = r1w
	} else {
		if o.r1Path != "" {
			if r1w, err = open("--R1", o.r1Path); err != nil {
				return err
			}
		}
		if o.r2Path != "" {
			if r2w, err = open("--R2", o.r2Path); err != nil {
				return err
			}
		}
	}
	if o.singlesPath != "" {
		if singles, err = open("--singletons", o.singlesPath); err != nil {
			return err
		}
	}

	// With a region the records come from the index, in coordinate order,
	// whatever the header says.
	coordSorted := headerSortOrder(header) == "coordinate" || o.reader.queryRegion() != ""
	p := newPairer(coordSorted, o.pairWindow, o.maxBuffered, o.tmpDir,
		func(a, b *fragment) error {
			if r1w != nil {
				if err := r1w.write(a); err != nil {
					return err
				}
			}
			if r2w != nil {
				return r2w.write(b)
			}
			return nil
		},
		func(f *fragment) error {
			if singles != nil {
				return singles.write(f)
			}
			return nil
		})
	for rec, err := range records {
		if err != nil {
			p.spill.remove()
			return err
		}
		if err := p.add(rec, toFragment(rec, tags)); err != nil {
			p.spill.remove()
			return err
		}
	}
	if err := p.finish(); err != nil {
		return err
	}
	if err := closeAll(); err != nil {
		return err
	}
	if p.singles > 0 && singles == nil {
		fmt.Fprintf(cmd.ErrOrStderr(), "%s: %d read(s) without a mate in the output were not written (--singletons FILE keeps them)\n", cmd.Name(), p.singles)
	}
	return nil
}

// normalizeTags expands a repeatable, comma-separated --write-tag flag into an
// ordered list of two-letter tag codes, preserving the order given and dropping
// empty entries.
func normalizeTags(writeTags []string) []string {
	var tags []string
	for _, v := range writeTags {
		for _, t := range strings.Split(v, ",") {
			if t = strings.TrimSpace(t); t != "" {
				tags = append(tags, t)
			}
		}
	}
	return tags
}

// buildTagComment formats the requested tags present on rec as tab-delimited
// SAM tag:type:value fields, matching SamRecord.String(). Tags absent from the
// record are omitted; the result is empty if none are present.
func buildTagComment(rec *htsio.SamRecord, tags []string) string {
	if len(tags) == 0 {
		return ""
	}
	var parts []string
	for _, tag := range tags {
		if t, ok := rec.Tags[tag]; ok {
			parts = append(parts, fmt.Sprintf("%s:%c:%s", tag, t.Type, t.Value))
		}
	}
	return strings.Join(parts, "\t")
}

var (
	samToFastaOpts samToFastxOpts
	samToFastqOpts samToFastxOpts
)

func init() {
	for _, c := range []struct {
		cmd  *cobra.Command
		opts *samToFastxOpts
	}{{samToFastaCmd, &samToFastaOpts}, {samToFastqCmd, &samToFastqOpts}} {
		f := c.cmd.Flags()
		o := c.opts
		f.StringArrayVar(&o.writeTags, "write-tag", nil, "SAM tag to write into the read comment (repeatable; comma-separated)")
		f.BoolVar(&o.includeSecondary, "include-secondary", false, "Also write secondary alignments (flag 0x100)")
		f.BoolVar(&o.includeSupplementary, "include-supplementary", false, "Also write supplementary alignments (flag 0x800)")
		f.StringVar(&o.r1Path, "R1", "", "Write the first read of each pair to this file, paired with --R2")
		f.StringVar(&o.r2Path, "R2", "", "Write the second read of each pair to this file, paired with --R1")
		f.BoolVar(&o.interleaved, "interleaved", false, "Write each pair as R1 then R2 to the one output")
		f.StringVar(&o.singlesPath, "singletons", "", "With pairing, write reads without a mate here (default: drop them)")
		f.IntVar(&o.pairWindow, "pair-window", 1_000_000, "With pairing, hold a read in memory only if its mate is at most this many bases ahead")
		f.IntVar(&o.maxBuffered, "max-buffered", 1_000_000, "With pairing, spill to disk once this many reads are waiting for a mate")
		f.StringVar(&o.tmpDir, "tmpdir", "", "Directory for pairing spill files (default: the system temp directory)")
		o.reader.register(c.cmd)
	}
}
