package samcmd

import (
	"bufio"
	"fmt"
	"os"
	"slices"
	"strings"

	"github.com/compgenlab/cghts/htsio"
	"github.com/compgenlab/cghts/vcf"
	"github.com/compgenlab/cgkit/internal/buildinfo"
	"github.com/compgenlab/cgkit/internal/locator"
	"github.com/spf13/cobra"
)

type samCountOpts struct {
	output    string
	bed       string
	bedExtend int
	gtf       string
	level     string
	gtfTags   []string

	flagRequired int
	flagExclude  int
	minMapQ      int
	properPairs  bool
	unique       bool
	contained    bool
	startOnly    bool
	libFR        bool
	libRF        bool
	libUnstr     bool
	cramRef      string
	tags         tagFilterFlags

	fpkm, tpm       bool
	incompatible    bool
	lenient, silent bool
}

var samCount samCountOpts

var samCountCmd = &cobra.Command{
	Use:     "sam-count [flags] <in.bam> (--bed regions.bed | --gtf genes.gtf)",
	Short:   "Count fragments per BED region, or per gene, transcript or exon of a GTF",
	GroupID: "samcmd",
	Long: `Count the fragments (read pairs, or unpaired reads) that align to each region
of a BED file or to each gene, transcript or exon of a GTF, with optional FPKM
and TPM. A port of ngsutilsj bam-count.

A fragment counts toward a feature when one of its aligned bases (M, =, X;
not a deletion, an intron skip, an insertion or a clip) falls in one of the
feature's intervals. A gene's intervals are the exons of all its
transcripts; a transcript's are its own exons; an exon and a BED region are
one interval each. Two mates that both hit a feature count once, so the
counts are fragments. A fragment hitting two overlapping features counts for
both (see --contained to tighten what counts).

Transcripts are counted more strictly: a fragment counts toward a transcript
only if it is compatible with it -- every read of the fragment lies wholly
in the transcript's exons, and every splice (N) in it is exactly one of the
transcript's introns. A read running into an intron counts for a transcript
that retains that intron and not for the spliced one; an unannotated or
shifted junction, or a skipped exon, counts for neither. Pairs are judged
whole, once both mates are seen. A fragment compatible with several
transcripts counts for each; unique_count is those compatible with this
transcript alone. With --level gene, --incompatible adds the fragments that
touch a gene's exons but fit none of its transcripts.

With --library-fr or --library-rf, only fragments on the feature's strand
count; FR is read 1 on the transcript's strand, RF is read 1 opposite it
(dUTP / TruSeq stranded). A BED region without a strand matches either.

The alignment file is read once, start to end, and must be coordinate-sorted;
it need not be indexed. Output rows are in annotation order. Starts are
0-based and ends exclusive, as in BED.

--fpkm and --tpm add length, fpkm and tpm columns. length is the bases the
feature's intervals cover (a gene's exons merged across transcripts). FPKM
divides by the total fragments with a passing alignment anywhere in the file
(reported in the header), so it does not depend on which features were
counted. TPM is relative to the features counted: count/length, scaled so the
column sums to one million. Neither uses an effective length.

Differences from ngsutilsj bam-count: features on contigs absent from the
alignment file are written with zero counts rather than dropped; a read
touching only the first base of an exon counts (ngsutilsj misses it by one);
and --bins and --tabix are not implemented.`,
	Args: cobra.ExactArgs(1),
	RunE: func(cmd *cobra.Command, args []string) error {
		return runSamCount(cmd, args[0], &samCount)
	},
}

func init() {
	f := samCountCmd.Flags()
	o := &samCount
	f.StringVarP(&o.output, "output", "o", "", "Output file (default stdout)")

	f.StringVar(&o.bed, "bed", "", "Count reads in these BED regions (gzipped or not)")
	f.IntVar(&o.bedExtend, "bed-extend", 0, "Widen each BED region by this many bases on both sides (the output shows the original coordinates)")
	f.StringVar(&o.gtf, "gtf", "", "Count reads for the genes, transcripts or exons of this GTF (gzipped or not)")
	f.StringVar(&o.level, "level", "gene", "With --gtf, what to count: gene, transcript or exon")
	f.StringSliceVar(&o.gtfTags, "gtf-tag", nil, "With --gtf, only use rows carrying all of these tag values (comma-separated or repeated, e.g. basic)")

	f.IntVar(&o.flagRequired, "flag-required", 0, "Count reads with all of these flag bits set")
	f.IntVar(&o.flagExclude, "flag-exclude", defaultVcfCountFlagExclude, "Exclude reads with any of these flag bits set (default excludes unmapped, secondary, QC-fail, duplicate, supplementary)")
	f.IntVar(&o.minMapQ, "min-mapq", 0, "Count reads with mapping quality at or above this value")
	f.BoolVar(&o.properPairs, "proper-pairs", false, "Only count properly paired reads (flag 0x2 set, mate mapped)")
	f.BoolVar(&o.unique, "unique", false, "Only count uniquely mapped reads (NH or IH of 1; without either, MAPQ above 0)")
	f.BoolVar(&o.contained, "contained", false, "A read's whole alignment must lie within one interval of the feature (excludes spliced reads)")
	f.BoolVar(&o.startOnly, "startonly", false, "Count a fragment only where its 5' end lies (read 1 of a pair)")
	f.BoolVar(&o.libFR, "library-fr", false, "Stranded library, read 1 on the transcript's strand")
	f.BoolVar(&o.libRF, "library-rf", false, "Stranded library, read 1 opposite the transcript's strand (dUTP, TruSeq stranded)")
	f.BoolVar(&o.libUnstr, "library-unstranded", false, "Unstranded library (the default)")
	f.StringVar(&o.cramRef, "cram-ref", "", "Reference FASTA for CRAM files (path, http(s):// URL, or s3://)")
	o.tags.register(samCountCmd)

	f.BoolVar(&o.incompatible, "incompatible", false, "With --level gene, add an incompatible_count column: fragments counted for the gene that fit none of its transcripts (intronic, retained introns, unannotated junctions)")
	f.BoolVar(&o.fpkm, "fpkm", false, "Add length and fpkm columns (fragments per kilobase per million passing fragments)")
	f.BoolVar(&o.tpm, "tpm", false, "Add length and tpm columns (transcripts per million, over the features counted)")
	f.BoolVar(&o.lenient, "lenient", false, "Accepted for ngsutilsj compatibility (no effect)")
	f.BoolVar(&o.silent, "silent", false, "Accepted for ngsutilsj compatibility (no effect)")

	samCountCmd.MarkFlagsMutuallyExclusive("bed", "gtf")
	samCountCmd.MarkFlagsOneRequired("bed", "gtf")
	samCountCmd.MarkFlagsMutuallyExclusive("library-fr", "library-rf", "library-unstranded")
}

func runSamCount(cmd *cobra.Command, bamPath string, o *samCountOpts) error {
	if o.bedExtend < 0 {
		return fmt.Errorf("--bed-extend must be >= 0")
	}
	if o.bed != "" && cmd.Flags().Changed("level") {
		return fmt.Errorf("--level applies to --gtf, not --bed")
	}
	if o.incompatible && (o.gtf == "" || o.level != "gene") {
		return fmt.Errorf("--incompatible applies to --gtf --level gene")
	}
	if o.output != "" && o.output != "-" {
		if err := locator.CheckLocalOutput("--output", o.output); err != nil {
			return err
		}
	}
	orient := libUnstranded
	switch {
	case o.libFR:
		orient = libFR
	case o.libRF:
		orient = libRF
	}

	// Filters are applied here rather than by the reader, so every record is
	// seen in order for the sortedness check.
	tagFilters, err := o.tags.parse()
	if err != nil {
		return err
	}
	filt := htsio.NewSamReaderOpts()
	flagReq, flagEx := o.flagRequired, o.flagExclude
	if o.properPairs {
		flagReq |= 0x2
		flagEx |= 0x8
	}
	if flagReq != 0 {
		filt.FlagRequired(flagReq)
	}
	if flagEx != 0 {
		filt.FlagFilter(flagEx)
	}
	if o.minMapQ > 0 {
		filt.MinMapQ(o.minMapQ)
	}
	for _, tf := range tagFilters {
		filt.AddTagFilter(tf)
	}

	var feats []*countFeature
	var header []string
	if o.bed != "" {
		feats, header, err = loadBedFeatures(o.bed, o.bedExtend)
	} else {
		feats, header, err = loadGtfFeatures(o.gtf, o.gtfTags, o.level, o.incompatible)
	}
	if err != nil {
		return err
	}

	readerOpts := htsio.NewSamReaderOpts()
	if o.cramRef != "" {
		readerOpts.RefPath(o.cramRef)
	}
	reader, err := htsio.OpenSamReader(cmd.Context(), bamPath, readerOpts)
	if err != nil {
		return fmt.Errorf("opening %s: %w", bamPath, err)
	}
	defer reader.Close()
	samHeader, err := reader.Header()
	if err != nil {
		return fmt.Errorf("reading header of %s: %w", bamPath, err)
	}
	for _, line := range samHeader.Lines {
		if strings.HasPrefix(line, "@HD") && (strings.Contains(line, "\tSO:queryname") || strings.Contains(line, "\tSO:unsorted")) {
			return fmt.Errorf("%s is not coordinate-sorted (%s); sort it with samtools sort", bamPath, line)
		}
	}
	refOrder := map[string]int{}
	var bamRefs []string
	for i, r := range samHeader.References() {
		refOrder[r.Name] = i
		bamRefs = append(bamRefs, r.Name)
	}

	// Features by the contig name the alignment file uses (chr1 / 1 / NC_...).
	contigs := vcf.NewContigConverter(bamRefs)
	byRef := map[string][]*countFeature{}
	missing := map[string]bool{}
	for _, f := range feats {
		name, ok := contigs.Resolve(f.ref)
		if !ok {
			missing[f.ref] = true
			continue
		}
		byRef[name] = append(byRef[name], f)
	}
	for _, fs := range byRef {
		slices.SortStableFunc(fs, func(a, b *countFeature) int { return a.start - b.start })
	}

	eng := &countEngine{orient: orient, unique: o.unique, contained: o.contained, startOnly: o.startOnly,
		pass: filt.PassesFilters, byRef: byRef}
	if err := eng.run(reader.Records(), refOrder); err != nil {
		return fmt.Errorf("%s: %w", bamPath, err)
	}

	out := cmd.OutOrStdout()
	if o.output != "" && o.output != "-" {
		fh, err := os.Create(o.output)
		if err != nil {
			return err
		}
		defer fh.Close()
		out = fh
	}
	w := bufio.NewWriter(out)
	byTx := o.gtf != "" && o.level == "transcript"
	fmt.Fprintln(w, "## program: "+buildinfo.String())
	fmt.Fprintln(w, "## cmd: "+buildinfo.CommandLine())
	fmt.Fprintln(w, "## input: "+bamPath)
	fmt.Fprintln(w, "## library-orientation: "+strings.ToUpper(orient))
	fmt.Fprintln(w, "## counts: number of fragments")
	if byTx {
		fmt.Fprintln(w, "## counts: fragments compatible with the transcript (all of each read in its exons, every splice one of its introns); unique_count: compatible with no other transcript")
	}
	if o.incompatible {
		fmt.Fprintln(w, "## counts: incompatible_count: fragments counted for the gene that fit none of its transcripts")
	}
	if o.startOnly {
		fmt.Fprintln(w, "## counts: starting positions only")
	}
	if len(o.gtfTags) > 0 {
		fmt.Fprintln(w, "## gtf-tags: "+strings.Join(o.gtfTags, ","))
	}
	if o.bed != "" {
		fmt.Fprintln(w, "## source: bed "+o.bed)
		if o.bedExtend > 0 {
			fmt.Fprintf(w, "## bed-extend: %d\n", o.bedExtend)
		}
	} else {
		fmt.Fprintln(w, "## source: gtf "+o.gtf)
		fmt.Fprintln(w, "## level: "+o.level)
	}
	if o.fpkm || o.tpm {
		fmt.Fprintf(w, "## total-fragments: %d\n", eng.total)
	}

	cols := append(slices.Clone(header), "read_count")
	if byTx {
		cols = append(cols, "unique_count")
	}
	if o.incompatible {
		cols = append(cols, "incompatible_count")
	}
	if o.fpkm || o.tpm {
		cols = append(cols, "length")
	}
	if o.fpkm {
		cols = append(cols, "fpkm")
	}
	if o.tpm {
		cols = append(cols, "tpm")
	}
	fmt.Fprintln(w, strings.Join(cols, "\t"))

	// TPM's denominator: the per-base rate summed over the features.
	var rateSum float64
	for _, f := range feats {
		if f.length > 0 {
			rateSum += float64(f.count) / float64(f.length)
		}
	}
	for _, f := range feats {
		row := append(slices.Clone(f.fields), fmt.Sprint(f.count))
		if byTx {
			row = append(row, fmt.Sprint(f.unique))
		}
		if o.incompatible {
			row = append(row, fmt.Sprint(f.incompatible))
		}
		if o.fpkm || o.tpm {
			row = append(row, fmt.Sprint(f.length))
		}
		if o.fpkm {
			v := 0.0
			if f.length > 0 && eng.total > 0 {
				v = float64(f.count) * 1e9 / (float64(f.length) * float64(eng.total))
			}
			row = append(row, formatNorm(v))
		}
		if o.tpm {
			v := 0.0
			if f.length > 0 && rateSum > 0 {
				v = float64(f.count) / float64(f.length) / rateSum * 1e6
			}
			row = append(row, formatNorm(v))
		}
		fmt.Fprintln(w, strings.Join(row, "\t"))
	}
	if err := w.Flush(); err != nil {
		return err
	}
	if len(missing) > 0 {
		names := make([]string, 0, len(missing))
		for n := range missing {
			names = append(names, n)
		}
		slices.Sort(names)
		fmt.Fprintf(cmd.ErrOrStderr(), "WARNING: %d annotation contig(s) are not in %s; their features are counted as 0: %s\n",
			len(names), bamPath, strings.Join(names, ", "))
	}
	return nil
}
