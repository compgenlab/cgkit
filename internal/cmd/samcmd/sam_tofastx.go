package samcmd

import (
	"fmt"
	"strings"

	"compress/gzip"
	"github.com/compgenlab/cghts/htsio"
	_ "github.com/compgenlab/cghts/htsio/bam"
	_ "github.com/compgenlab/cghts/htsio/cram"
	_ "github.com/compgenlab/cghts/htsio/sam"
	"io"
	"os"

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

Only primary alignments are written by default. A secondary alignment (flag
0x100) is an alternative placement of a read already written; a supplementary
one (0x800) is another piece of a chimeric read, usually hard-clipped to that
piece. --include-secondary and --include-supplementary write them too, and
--flag-exclude adds to this default. A record with no sequence (SEQ "*", as
aligners often write for secondary alignments) is skipped and counted.

Pairs. --R1 FILE and --R2 FILE write the first and second read of each pair to
their own files; --interleaved writes each pair as R1 then R2 to the one
output. --dedup writes each read once without pairing. In these modes every
record is grouped by read name before anything is written (an external merge
sort: --sort-mem of records at a time are sorted and spilled to --tmpdir, then
merged), so the input can be in any order and nothing about a read is decided
until all of its records are in hand. Each mate is written from its best
record: whole before hard-clipped, primary before secondary, longer before
shorter, then first in the input; supplementary records are never used. A
read with no primary record is still written from a secondary one that has a
sequence. Extra primary records are duplicates, dropped and counted. A mate
whose partner is absent (filtered out, or not in the input), and a read that
is not paired, go to --singletons FILE, or are dropped with a count on stderr.
Output is in read-name order; it depends only on the input, so --R1 and --R2
may also be given in separate runs and still line up. Read names are written
unchanged, without /1 or /2. The sort's temporary files are always
gzip-compressed.

An output whose name ends in .gz is gzip-compressed; --gz compresses every
output, stdout included.

  sam-tofastq in.bam --R1 reads_R1.fastq.gz --R2 reads_R2.fastq.gz
  sam-tofastq --interleaved in.bam | bwa mem -p ref.fa -`

// sortMemHelp explains --sort-mem in reads. A buffered record costs about its
// name, sequence, quality and comment plus 96 bytes (fragment.size); 768M is
// samtools sort's default.
const sortMemHelp = "768M holds about 1.8 million 150 bp reads or 40,000 10 kb reads (process peak is about 1.5-2x this)"

// samToFastxOpts holds one command's flags; sam-tofasta and sam-tofastq each
// have their own, since cobra binds a flag to a variable per command.
type samToFastxOpts struct {
	reader    samReaderFlags
	writeTags []string

	includeSecondary, includeSupplementary bool

	r1Path, r2Path, singlesPath string
	interleaved, dedup, gz      bool
	sortMem, tmpDir             string
}

func (o *samToFastxOpts) paired() bool {
	return o.r1Path != "" || o.r2Path != "" || o.interleaved
}

// grouped reports whether records are grouped by name before writing.
func (o *samToFastxOpts) grouped() bool {
	return o.paired() || o.dedup
}

// flagExclude returns the flag bits the reader drops. Streaming, that is
// --flag-exclude plus whichever of secondary/supplementary was not asked for.
// Grouped, supplementary records are always dropped (only ever part of a
// read) and secondary ones kept as candidates, used only where no primary
// record exists; --flag-exclude 0x100 drops them too.
func (o *samToFastxOpts) flagExclude() int {
	ex := o.reader.flagExclude
	if o.grouped() {
		return ex | 0x800
	}
	if !o.includeSecondary {
		ex |= 0x100
	}
	if !o.includeSupplementary {
		ex |= 0x800
	}
	return ex
}

// checkModes refuses the flag combinations that cannot be honoured.
func (o *samToFastxOpts) checkModes(args []string) error {
	split := o.r1Path != "" || o.r2Path != ""
	switch {
	case o.singlesPath != "" && !o.paired():
		return fmt.Errorf("--singletons needs --R1, --R2 or --interleaved")
	case split && o.interleaved:
		return fmt.Errorf("--interleaved writes both mates to one output; it cannot be combined with --R1/--R2")
	case split && len(args) > 1:
		return fmt.Errorf("with --R1/--R2 the reads go to those files; drop the output argument %q", args[1])
	case o.r1Path != "" && o.r1Path == o.r2Path:
		return fmt.Errorf("--R1 and --R2 name the same file; use --interleaved for one output")
	case o.dedup && o.paired():
		return fmt.Errorf("--dedup is implied by --R1/--R2/--interleaved; drop it")
	case o.grouped() && (o.includeSecondary || o.includeSupplementary):
		return fmt.Errorf("pairing and --dedup write one record per read; they cannot be combined with --include-secondary or --include-supplementary")
	}
	return nil
}

// fxWriter writes fragments as FASTA or FASTQ. gz and file are set only
// when --gz compresses an output whose name does not already ask for it;
// seqio handles a ".gz" name itself.
type fxWriter struct {
	fa   *seqio.FastaWriter
	fq   *seqio.FastqWriter
	gz   *gzip.Writer
	file *os.File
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
// one that says whether the file is whole. Safe to call more than once.
func (w *fxWriter) close() error {
	var err error
	switch {
	case w.fq != nil:
		err = w.fq.Close()
	case w.fa != nil:
		err = w.fa.Close()
	}
	w.fq, w.fa = nil, nil
	if w.gz != nil {
		if cerr := w.gz.Close(); err == nil {
			err = cerr
		}
		w.gz = nil
	}
	if w.file != nil {
		if cerr := w.file.Close(); err == nil {
			err = cerr
		}
		w.file = nil
	}
	return err
}

// openFx opens path for writing, or stdout for "" or "-". A name ending in
// ".gz" is gzip-compressed; so is anything else when gz is set.
func openFx(stdout io.Writer, what, path string, fastq, gz bool) (*fxWriter, error) {
	toStdout := path == "" || path == "-"
	if !toStdout {
		if err := locator.CheckLocalOutput(what, path); err != nil {
			return nil, err
		}
	}
	if !toStdout && (!gz || strings.HasSuffix(path, ".gz")) {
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

	fw := &fxWriter{}
	out := stdout
	if !toStdout {
		fh, err := os.Create(path)
		if err != nil {
			return nil, fmt.Errorf("open %s: %w", what, err)
		}
		fw.file, out = fh, fh
	}
	if gz {
		fw.gz = gzip.NewWriter(out)
		out = fw.gz
	}
	if fastq {
		fw.fq = seqio.NewFastqWriter(out)
	} else {
		fw.fa = seqio.NewFastaWriter(out)
	}
	return fw, nil
}

// hasSequence reports whether a record carries the read's bases. Aligners
// commonly write SEQ "*" for secondary alignments; written out, that would be
// a read whose sequence and quality are both the single character "*".
func hasSequence(rec *htsio.SamRecord) bool {
	return rec.Seq != "" && rec.Seq != "*"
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
		name:      rec.ReadName,
		comment:   buildTagComment(rec, tags),
		seq:       seq,
		qual:      qual,
		mate:      mateOf(rec.Flag),
		secondary: rec.IsSecondary(),
		clipped:   isHardClipped(rec),
	}
}

// runSamToFastx converts SAM/BAM/CRAM reads to FASTA (fastq=false) or FASTQ
// (fastq=true): streamed one record at a time, or, with --R1/--R2/
// --interleaved/--dedup, grouped by read name first.
func runSamToFastx(cmd *cobra.Command, args []string, fastq bool, o *samToFastxOpts) error {
	if err := o.checkModes(args); err != nil {
		return err
	}
	memLimit, err := parseByteSize(o.sortMem)
	if err != nil {
		return fmt.Errorf("--sort-mem: %w", err)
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

	// Before any output is opened, so a bad region leaves no empty file behind.
	records, err := o.reader.records(reader)
	if err != nil {
		return err
	}

	// Every writer is closed exactly once, and the first close error is the
	// one returned: a close is where a full disk shows up.
	var writers []*fxWriter
	open := func(what, path string) (*fxWriter, error) {
		w, err := openFx(cmd.OutOrStdout(), what, path, fastq, o.gz)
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

	positional := ""
	if len(args) > 1 {
		positional = args[1]
	}
	var noSeq int
	report := func(format string, a ...any) {
		fmt.Fprintf(cmd.ErrOrStderr(), cmd.Name()+": "+format+"\n", a...)
	}

	if !o.grouped() {
		w, err := open("output", positional)
		if err != nil {
			return err
		}
		for rec, err := range records {
			if err != nil {
				return err
			}
			if !hasSequence(rec) {
				noSeq++
				continue
			}
			if err := w.write(toFragment(rec, tags)); err != nil {
				return err
			}
		}
		if err := closeAll(); err != nil {
			return err
		}
		if noSeq > 0 {
			report("%d record(s) with no sequence (SEQ *) were skipped", noSeq)
		}
		return nil
	}

	// Grouped: every record goes into the sort first, so a read is only
	// written once all of its records have been seen.
	g := newGrouper(memLimit, o.tmpDir)
	defer g.remove()
	for rec, err := range records {
		if err != nil {
			return err
		}
		if !hasSequence(rec) {
			noSeq++
			continue
		}
		if err := g.add(toFragment(rec, tags)); err != nil {
			return err
		}
	}

	var r1w, r2w, singles, all *fxWriter
	switch {
	case o.interleaved:
		if r1w, err = open("output", positional); err != nil {
			return err
		}
		r2w = r1w
	case o.paired():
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
	default: // --dedup
		if all, err = open("output", positional); err != nil {
			return err
		}
	}
	if o.singlesPath != "" {
		if singles, err = open("--singletons", o.singlesPath); err != nil {
			return err
		}
	}

	var pairs, single, duplicates, fallbacks int
	writeSingle := func(f *fragment) error {
		single++
		if singles != nil {
			return singles.write(f)
		}
		return nil
	}
	err = g.groups(func(group []*fragment) error {
		c := chooseRecords(group)
		duplicates += c.duplicates
		fallbacks += c.fallbacks
		if all != nil {
			for _, f := range c.best {
				if f != nil {
					if err := all.write(f); err != nil {
						return err
					}
				}
			}
			return nil
		}
		if c.best[0] != nil {
			if err := writeSingle(c.best[0]); err != nil {
				return err
			}
		}
		r1, r2 := c.best[1], c.best[2]
		if r1 == nil || r2 == nil {
			for _, f := range []*fragment{r1, r2} {
				if f != nil {
					if err := writeSingle(f); err != nil {
						return err
					}
				}
			}
			return nil
		}
		pairs++
		if r1w != nil {
			if err := r1w.write(r1); err != nil {
				return err
			}
		}
		if r2w != nil {
			return r2w.write(r2)
		}
		return nil
	})
	if err != nil {
		return err
	}
	if err := closeAll(); err != nil {
		return err
	}

	if noSeq > 0 {
		report("%d record(s) with no sequence (SEQ *) were skipped", noSeq)
	}
	if duplicates > 0 {
		report("%d duplicate primary record(s) were dropped (one record written per read)", duplicates)
	}
	if fallbacks > 0 {
		report("%d read(s) had no whole primary record and were written from a secondary or hard-clipped one", fallbacks)
	}
	if o.paired() && single > 0 && singles == nil {
		report("%d read(s) without a mate were not written (--singletons FILE keeps them)", single)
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
		f.StringVar(&o.r1Path, "R1", "", "Write the first read of each pair to this file")
		f.StringVar(&o.r2Path, "R2", "", "Write the second read of each pair to this file")
		f.BoolVar(&o.interleaved, "interleaved", false, "Write each pair as R1 then R2 to the one output")
		f.BoolVar(&o.dedup, "dedup", false, "Write each read once, from its best record, without pairing")
		f.BoolVar(&o.gz, "gz", false, "Gzip-compress every output, stdout included (a name ending in .gz always is)")
		f.StringVar(&o.singlesPath, "singletons", "", "With pairing, write reads without a mate here (default: drop them)")
		f.StringVar(&o.sortMem, "sort-mem", "768M", "With pairing or --dedup, records held in memory per sort run before spilling to disk; "+sortMemHelp)
		f.StringVar(&o.tmpDir, "tmpdir", "", "Directory for sort spill files (default: the system temp directory)")
		o.reader.register(c.cmd)
	}
}
