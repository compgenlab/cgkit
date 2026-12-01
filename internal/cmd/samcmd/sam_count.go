package samcmd

import (
	"bufio"
	"fmt"
	"os"
	"slices"
	"strconv"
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
	value           string
	names           []string
	lenient, silent bool
}

var samCount samCountOpts

var samCountCmd = &cobra.Command{
	Use:     "sam-count [flags] <in.bam>... (--bed regions.bed | --gtf genes.gtf)",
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

Several alignment files make one wide table, ready for edgeR or DESeq2: the
feature's columns and its length, then one column per sample holding one
value -- read_count unless --value names another (unique_count,
incompatible_count, fpkm or tpm). Each file is its own pass; the annotation
is read once. A sample is named by its @RG SM when the file has exactly one,
else by its file name; --names gives them outright. Give DE tools the raw
read_count, never fpkm or tpm. One file keeps the single-sample layout above
unless --value is given.

Differences from ngsutilsj bam-count: features on contigs absent from the
alignment file are written with zero counts rather than dropped; a read
touching only the first base of an exon counts (ngsutilsj misses it by one);
and --bins and --tabix are not implemented.`,
	Args: cobra.MinimumNArgs(1),
	RunE: func(cmd *cobra.Command, args []string) error {
		return runSamCount(cmd, args, &samCount)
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
	f.StringVar(&o.value, "value", "", "Wide table: the value in each sample's column -- read_count (the default with several inputs), unique_count, incompatible_count, fpkm or tpm")
	f.StringSliceVar(&o.names, "names", nil, "Sample names for the inputs, in order (comma-separated; default: each file's @RG SM, else its file name)")
	f.BoolVar(&o.lenient, "lenient", false, "Accepted for ngsutilsj compatibility (no effect)")
	f.BoolVar(&o.silent, "silent", false, "Accepted for ngsutilsj compatibility (no effect)")

	samCountCmd.MarkFlagsMutuallyExclusive("bed", "gtf")
	samCountCmd.MarkFlagsOneRequired("bed", "gtf")
	samCountCmd.MarkFlagsMutuallyExclusive("library-fr", "library-rf", "library-unstranded")
}

// countSample is one alignment file's results, by feature index.
type countSample struct {
	name, path         string
	total              int64
	count, unique, inc []int64
	missing            []string // annotation contigs this file lacks
}

// sampleName is a file's SM when its @RG lines agree on exactly one, else the
// file name without its directory and alignment extension.
func sampleName(h *htsio.SamHeader, path string) string {
	sms := map[string]bool{}
	for _, line := range h.Lines {
		if !strings.HasPrefix(line, "@RG") {
			continue
		}
		for _, f := range strings.Split(line, "\t") {
			if v, ok := strings.CutPrefix(f, "SM:"); ok && v != "" {
				sms[v] = true
			}
		}
	}
	if len(sms) == 1 {
		for sm := range sms {
			return sm
		}
	}
	base := path
	if i := strings.LastIndexAny(base, "/\\"); i >= 0 {
		base = base[i+1:]
	}
	for _, ext := range []string{".gz", ".bam", ".cram", ".sam"} {
		base = strings.TrimSuffix(base, ext)
	}
	return base
}

// checkCountHeader refuses a file whose header says it is not
// coordinate-sorted, before any counting.
func checkCountHeader(h *htsio.SamHeader, path string) error {
	for _, line := range h.Lines {
		if strings.HasPrefix(line, "@HD") && (strings.Contains(line, "\tSO:queryname") || strings.Contains(line, "\tSO:unsorted")) {
			return fmt.Errorf("%s is not coordinate-sorted (%s); sort it with samtools sort", path, line)
		}
	}
	return nil
}

func runSamCount(cmd *cobra.Command, paths []string, o *samCountOpts) error {
	if o.bedExtend < 0 {
		return fmt.Errorf("--bed-extend must be >= 0")
	}
	if o.bed != "" && cmd.Flags().Changed("level") {
		return fmt.Errorf("--level applies to --gtf, not --bed")
	}
	wide := len(paths) > 1 || o.value != ""
	value := o.value
	if value == "" {
		value = "read_count"
	}
	switch value {
	case "read_count", "fpkm", "tpm":
	case "unique_count":
		if o.gtf == "" || o.level != "transcript" {
			return fmt.Errorf("--value unique_count applies to --gtf --level transcript")
		}
	case "incompatible_count":
		o.incompatible = true
	default:
		return fmt.Errorf("--value must be read_count, unique_count, incompatible_count, fpkm or tpm, not %q", o.value)
	}
	if o.incompatible && (o.gtf == "" || o.level != "gene") {
		return fmt.Errorf("--incompatible applies to --gtf --level gene")
	}
	if wide && (o.fpkm || o.tpm) {
		return fmt.Errorf("with several inputs each sample has one column: use --value fpkm or --value tpm instead of --fpkm/--tpm")
	}
	if len(o.names) > 0 && len(o.names) != len(paths) {
		return fmt.Errorf("--names gives %d names for %d inputs", len(o.names), len(paths))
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
	readerOpts := htsio.NewSamReaderOpts()
	if o.cramRef != "" {
		readerOpts.RefPath(o.cramRef)
	}

	// Every input's header first: a missing file, an unsorted one or a clash
	// of names should not wait for the samples before it to be counted.
	samples := make([]*countSample, len(paths))
	seen := map[string]string{}
	for i, path := range paths {
		reader, err := htsio.OpenSamReader(cmd.Context(), path, readerOpts)
		if err != nil {
			return fmt.Errorf("opening %s: %w", path, err)
		}
		h, err := reader.Header()
		reader.Close()
		if err != nil {
			return fmt.Errorf("reading header of %s: %w", path, err)
		}
		if err := checkCountHeader(h, path); err != nil {
			return err
		}
		name := sampleName(h, path)
		if len(o.names) > 0 {
			name = o.names[i]
		}
		if prev, ok := seen[name]; ok {
			return fmt.Errorf("%s and %s are both sample %q; name them with --names", prev, path, name)
		}
		seen[name] = path
		samples[i] = &countSample{name: name, path: path}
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

	for _, smp := range samples {
		if err := countOneSample(cmd, smp, feats, readerOpts, filt, orient, o); err != nil {
			return err
		}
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
	if !wide {
		fmt.Fprintln(w, "## input: "+samples[0].path)
	}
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
	if wide {
		fmt.Fprintln(w, "## value: "+value)
		for _, smp := range samples {
			fmt.Fprintf(w, "## sample: %s\tinput=%s\ttotal-fragments=%d\n", smp.name, smp.path, smp.total)
		}
	} else if o.fpkm || o.tpm {
		fmt.Fprintf(w, "## total-fragments: %d\n", samples[0].total)
	}

	if wide {
		cols := append(slices.Clone(header), "length")
		for _, smp := range samples {
			cols = append(cols, smp.name)
		}
		fmt.Fprintln(w, strings.Join(cols, "\t"))
		cells := make([][]string, len(samples))
		for s, smp := range samples {
			cells[s] = sampleColumn(smp, feats, value)
		}
		for i, f := range feats {
			row := append(slices.Clone(f.fields), strconv.Itoa(f.length))
			for s := range samples {
				row = append(row, cells[s][i])
			}
			fmt.Fprintln(w, strings.Join(row, "\t"))
		}
	} else {
		smp := samples[0]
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
		var fpkm, tpm []string
		if o.fpkm {
			fpkm = sampleColumn(smp, feats, "fpkm")
		}
		if o.tpm {
			tpm = sampleColumn(smp, feats, "tpm")
		}
		for i, f := range feats {
			row := append(slices.Clone(f.fields), strconv.FormatInt(smp.count[i], 10))
			if byTx {
				row = append(row, strconv.FormatInt(smp.unique[i], 10))
			}
			if o.incompatible {
				row = append(row, strconv.FormatInt(smp.inc[i], 10))
			}
			if o.fpkm || o.tpm {
				row = append(row, strconv.Itoa(f.length))
			}
			if o.fpkm {
				row = append(row, fpkm[i])
			}
			if o.tpm {
				row = append(row, tpm[i])
			}
			fmt.Fprintln(w, strings.Join(row, "\t"))
		}
	}
	if err := w.Flush(); err != nil {
		return err
	}
	for _, smp := range samples {
		if len(smp.missing) > 0 {
			fmt.Fprintf(cmd.ErrOrStderr(), "WARNING: %d annotation contig(s) are not in %s; their features are counted as 0: %s\n",
				len(smp.missing), smp.path, strings.Join(smp.missing, ", "))
		}
	}
	return nil
}

// countOneSample makes one pass over one alignment file, leaving its counts
// in smp. Features are matched to the file's own contig names, which may be
// spelled differently from one file to the next.
func countOneSample(cmd *cobra.Command, smp *countSample, feats []*countFeature, readerOpts, filt *htsio.SamReaderOpts, orient string, o *samCountOpts) error {
	reader, err := htsio.OpenSamReader(cmd.Context(), smp.path, readerOpts)
	if err != nil {
		return fmt.Errorf("opening %s: %w", smp.path, err)
	}
	defer reader.Close()
	samHeader, err := reader.Header()
	if err != nil {
		return fmt.Errorf("reading header of %s: %w", smp.path, err)
	}
	refOrder := map[string]int{}
	var bamRefs []string
	for i, r := range samHeader.References() {
		refOrder[r.Name] = i
		bamRefs = append(bamRefs, r.Name)
	}
	contigs := vcf.NewContigConverter(bamRefs)
	byRef := map[string][]*countFeature{}
	missing := map[string]bool{}
	for _, f := range feats {
		f.count, f.unique, f.incompatible = 0, 0, 0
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
		return fmt.Errorf("%s: %w", smp.path, err)
	}
	smp.total = eng.total
	smp.count = make([]int64, len(feats))
	smp.unique = make([]int64, len(feats))
	smp.inc = make([]int64, len(feats))
	for i, f := range feats {
		smp.count[i], smp.unique[i], smp.inc[i] = f.count, f.unique, f.incompatible
	}
	for n := range missing {
		smp.missing = append(smp.missing, n)
	}
	slices.Sort(smp.missing)
	return nil
}

// sampleColumn renders one value for every feature of one sample. FPKM
// divides by the sample's passing fragments; TPM by its per-base rates summed
// over the features.
func sampleColumn(smp *countSample, feats []*countFeature, value string) []string {
	out := make([]string, len(feats))
	var rateSum float64
	if value == "tpm" {
		for i, f := range feats {
			if f.length > 0 {
				rateSum += float64(smp.count[i]) / float64(f.length)
			}
		}
	}
	for i, f := range feats {
		switch value {
		case "read_count":
			out[i] = strconv.FormatInt(smp.count[i], 10)
		case "unique_count":
			out[i] = strconv.FormatInt(smp.unique[i], 10)
		case "incompatible_count":
			out[i] = strconv.FormatInt(smp.inc[i], 10)
		case "fpkm":
			v := 0.0
			if f.length > 0 && smp.total > 0 {
				v = float64(smp.count[i]) * 1e9 / (float64(f.length) * float64(smp.total))
			}
			out[i] = formatNorm(v)
		case "tpm":
			v := 0.0
			if f.length > 0 && rateSum > 0 {
				v = float64(smp.count[i]) / float64(f.length) / rateSum * 1e6
			}
			out[i] = formatNorm(v)
		}
	}
	return out
}
