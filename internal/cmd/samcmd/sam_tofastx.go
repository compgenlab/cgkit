package samcmd

import (
	"fmt"
	"strings"

	"github.com/compgenlab/cghts/htsio"
	_ "github.com/compgenlab/cghts/htsio/bam"
	_ "github.com/compgenlab/cghts/htsio/cram"
	_ "github.com/compgenlab/cghts/htsio/sam"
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

--R1 / --R2 write only the first / second read of each pair (flags 0x40 /
0x80), one file per run, so a paired BAM becomes two FASTQ files:

  sam-tofastq --R1 in.bam reads_R1.fastq.gz
  sam-tofastq --R2 in.bam reads_R2.fastq.gz

The two files line up only if every pair is written to both in the same order,
so --R1/--R2 refuse a coordinate-sorted input (sort by name first, or collate)
and the filters that can keep one mate and drop the other (--region, --ref,
--min-mapq, tag filters). Read names are written as they are, without /1 or /2.`

// samToFastxOpts holds one command's flags; sam-tofasta and sam-tofastq each
// have their own, since cobra binds a flag to a variable per command.
type samToFastxOpts struct {
	reader    samReaderFlags
	writeTags []string
	r1, r2    bool

	includeSecondary, includeSupplementary bool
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

// mateFlag returns the SAM flag bit --R1/--R2 require (0 when neither is set).
func (o *samToFastxOpts) mateFlag() int {
	switch {
	case o.r1:
		return 0x40
	case o.r2:
		return 0x80
	}
	return 0
}

// checkMateSelection refuses the --R1/--R2 runs whose two output files would
// not pair up. Each run is a separate pass that cannot see the other, so the
// only way to keep R1 and R2 files in step is to make sure both passes keep
// the same pairs in the same order: no coordinate order (mates are written
// wherever each one aligned) and no filter that judges a mate on its own.
func (o *samToFastxOpts) checkMateSelection(header *htsio.SamHeader, hasTagFilters bool) error {
	sel := "--R1"
	if o.r2 {
		sel = "--R2"
	}
	switch {
	case o.reader.region != "":
		return fmt.Errorf("%s cannot be combined with --region: a pair whose mates align apart keeps only the mate inside it", sel)
	case o.reader.ref != "":
		return fmt.Errorf("%s cannot be combined with --ref: a pair whose mates align to different references keeps only one", sel)
	case o.reader.minMapQ > 0:
		return fmt.Errorf("%s cannot be combined with --min-mapq: mates have their own mapping qualities, so one can pass and the other not", sel)
	case hasTagFilters:
		return fmt.Errorf("%s cannot be combined with tag filters: mates carry their own tags, so one can pass and the other not", sel)
	}
	if so := headerSortOrder(header); so == "coordinate" {
		return fmt.Errorf("%s needs a name-grouped input, but this one is coordinate-sorted (@HD SO:coordinate): "+
			"the R1 and R2 files would list pairs in different orders. Sort by name (samtools sort -n) or collate (samtools collate) first", sel)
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

// runSamToFastx converts SAM/BAM/CRAM reads to FASTA (fastq=false) or FASTQ
// (fastq=true). Reverse-strand reads are reverse-complemented. Tags listed in
// writeTags are emitted into the record comment as tab-delimited SAM
// tag:type:value fields; tags absent from a record are omitted.
func runSamToFastx(cmd *cobra.Command, args []string, fastq bool, o *samToFastxOpts) error {

	opts, err := o.reader.buildReaderOpts()
	if err != nil {
		return err
	}
	tagFilters, err := o.reader.tags.parse()
	if err != nil {
		return err
	}
	hasTagFilters := len(tagFilters) > 0
	opts.FlagFilter(o.flagExclude())
	if mate := o.mateFlag(); mate != 0 {
		opts.FlagRequired(o.reader.flagRequired | mate)
	}

	tags := normalizeTags(o.writeTags)

	inputFile := args[0]
	reader, err := htsio.OpenSamReader(cmd.Context(), inputFile, opts)
	if err != nil {
		return err
	}
	defer reader.Close()

	if o.mateFlag() != 0 {
		header, err := reader.Header()
		if err != nil {
			return fmt.Errorf("read header: %w", err)
		}
		if err := o.checkMateSelection(header, hasTagFilters); err != nil {
			return err
		}
	}

	// Before the output is opened, so a bad region leaves no empty file behind.
	records, err := o.reader.records(reader)
	if err != nil {
		return err
	}

	var fastaWriter *seqio.FastaWriter
	var fastqWriter *seqio.FastqWriter

	if len(args) > 1 {
		outputFile := args[1]
		if err := locator.CheckLocalOutput("output", outputFile); err != nil {
			return err
		}
		if fastq {
			fastqWriter, err = seqio.OpenFastqWriter(outputFile)
			if err != nil {
				return fmt.Errorf("open FASTQ output: %w", err)
			}
		} else {
			fastaWriter, err = seqio.OpenFastaWriter(outputFile)
			if err != nil {
				return fmt.Errorf("open FASTA output: %w", err)
			}
		}
	} else {
		if fastq {
			fastqWriter = seqio.NewFastqWriter(cmd.OutOrStdout())
		} else {
			fastaWriter = seqio.NewFastaWriter(cmd.OutOrStdout())
		}
	}
	if fastqWriter != nil {
		defer fastqWriter.Close()
	}
	if fastaWriter != nil {
		defer fastaWriter.Close()
	}

	for rec, err := range records {
		if err != nil {
			return err
		}

		seq := rec.Seq
		qual := rec.Qual

		// Reverse complement if on reverse strand.
		if rec.IsReverse() {
			seq = sequtils.ReverseComplement(seq)
			qual = stringutils.ReverseString(qual)
		}

		comment := buildTagComment(rec, tags)

		if fastq {
			if err := fastqWriter.WriteRecord(rec.ReadName, comment, seq, qual); err != nil {
				return fmt.Errorf("write FASTQ: %w", err)
			}
		} else {
			if err := fastaWriter.WriteRecord(rec.ReadName, comment, seq); err != nil {
				return fmt.Errorf("write FASTA: %w", err)
			}
		}
	}

	// Close explicitly: the deferred closes discard their errors, and this is
	// where the buffered output is flushed and any gzip trailer written.
	if fastqWriter != nil {
		return fastqWriter.Close()
	}
	if fastaWriter != nil {
		return fastaWriter.Close()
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
		f.StringArrayVar(&c.opts.writeTags, "write-tag", nil, "SAM tag to write into the read comment (repeatable; comma-separated)")
		f.BoolVar(&c.opts.r1, "R1", false, "Write only the first read of each pair (flag 0x40)")
		f.BoolVar(&c.opts.r2, "R2", false, "Write only the second read of each pair (flag 0x80)")
		c.cmd.MarkFlagsMutuallyExclusive("R1", "R2")
		f.BoolVar(&c.opts.includeSecondary, "include-secondary", false, "Also write secondary alignments (flag 0x100)")
		f.BoolVar(&c.opts.includeSupplementary, "include-supplementary", false, "Also write supplementary alignments (flag 0x800)")
		c.opts.reader.register(c.cmd)
	}
}
