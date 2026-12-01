package samcmd

import (
	"bufio"
	"compress/gzip"
	"fmt"
	"io"
	"os"
	"slices"
	"strconv"
	"strings"

	"github.com/compgenlab/cghts/bed"
	"github.com/compgenlab/cghts/gtf"
	"github.com/compgenlab/cgkit/internal/locator"
)

// countBlock is a 0-based half-open interval.
type countBlock struct{ start, end int }

// countFeature is one row of sam-count's output: the intervals whose reads it
// counts and the columns that describe it.
type countFeature struct {
	ref    string     // as the annotation spells it
	strand bed.Strand // StrandNone when the source gives none
	blocks []countBlock
	fields []string

	start, end int // extent of blocks
	length     int // bases covered by blocks (overlaps counted once)
	count      int64

	// Transcript structure, for the compatibility rule. A transcript row
	// holds itself and counts by compatibility (byCompat); a gene row holds
	// its transcripts when --incompatible asks which of its fragments fit
	// none of them.
	txs            []*txModel
	byCompat       bool
	reportIncompat bool
	unique         int64 // fragments compatible with this transcript alone
	incompatible   int64 // fragments counted for this gene that fit none of its transcripts
}

// finish sorts and merges the blocks and sets the extent and length. Merging
// touching blocks as well as overlapping ones changes nothing a read can hit,
// and leaves fewer blocks to search.
func (f *countFeature) finish() {
	slices.SortFunc(f.blocks, func(a, b countBlock) int {
		if a.start != b.start {
			return a.start - b.start
		}
		return a.end - b.end
	})
	merged := f.blocks[:0]
	for _, b := range f.blocks {
		if n := len(merged); n > 0 && b.start <= merged[n-1].end {
			merged[n-1].end = max(merged[n-1].end, b.end)
			continue
		}
		merged = append(merged, b)
	}
	f.blocks = merged
	f.length = 0
	for _, b := range f.blocks {
		f.length += b.end - b.start
	}
	if len(f.blocks) > 0 {
		f.start, f.end = f.blocks[0].start, f.blocks[len(f.blocks)-1].end
	}
}

// openText opens a local, possibly gzipped, text file.
func openText(path string) (io.Reader, func(), error) {
	if locator.IsRemote(path) {
		return nil, nil, fmt.Errorf("%s: remote annotation files are not supported here; use a local file", path)
	}
	f, err := os.Open(path)
	if err != nil {
		return nil, nil, err
	}
	br := bufio.NewReaderSize(f, 1<<20)
	if magic, err := br.Peek(2); err == nil && magic[0] == 0x1f && magic[1] == 0x8b {
		gz, err := gzip.NewReader(br)
		if err != nil {
			f.Close()
			return nil, nil, fmt.Errorf("%s: %w", path, err)
		}
		return gz, func() { gz.Close(); f.Close() }, nil
	}
	return br, func() { f.Close() }, nil
}

// loadBedFeatures reads one feature per BED line, its own columns as the
// output fields (as ngsutilsj does). extend widens each region on both sides.
// The header names the columns of the first line.
func loadBedFeatures(path string, extend int) ([]*countFeature, []string, error) {
	r, closeFn, err := openText(path)
	if err != nil {
		return nil, nil, err
	}
	defer closeFn()
	var feats []*countFeature
	numCols := 0
	sc := bufio.NewScanner(r)
	sc.Buffer(make([]byte, 0, 64*1024), 16*1024*1024)
	lineNo := 0
	for sc.Scan() {
		lineNo++
		line := strings.TrimRight(sc.Text(), " \t\r")
		if line == "" || line[0] == '#' || strings.HasPrefix(line, "track") || strings.HasPrefix(line, "browser") {
			continue
		}
		cols := strings.Split(line, "\t")
		if len(cols) < 3 {
			return nil, nil, fmt.Errorf("%s line %d: a BED line needs chrom, start and end", path, lineNo)
		}
		start, err1 := strconv.Atoi(cols[1])
		end, err2 := strconv.Atoi(cols[2])
		if err1 != nil || err2 != nil || start < 0 || end < start {
			return nil, nil, fmt.Errorf("%s line %d: bad interval %s-%s", path, lineNo, cols[1], cols[2])
		}
		if numCols == 0 {
			numCols = len(cols)
		}
		strand := bed.StrandNone
		if len(cols) > 5 {
			strand = bed.ParseStrand(cols[5])
		}
		f := &countFeature{ref: cols[0], strand: strand, fields: cols,
			blocks: []countBlock{{max(0, start-extend), end + extend}}}
		f.finish()
		feats = append(feats, f)
	}
	if err := sc.Err(); err != nil {
		return nil, nil, fmt.Errorf("%s: %w", path, err)
	}
	tmpl := []string{"chrom", "start", "end", "name", "score", "strand"}
	header := make([]string, numCols)
	for i := range header {
		if i < len(tmpl) {
			header[i] = tmpl[i]
		} else {
			header[i] = "col" + strconv.Itoa(i+1)
		}
	}
	return feats, header, nil
}

// loadGtfFeatures builds features at one level from cghts's gene structures
// (gtf.LoadStructures: transcripts' merged exons, streamed gene by gene, never
// the full model, which is gigabytes for GENCODE). Coordinates in the output
// are 0-based starts and exclusive ends, as in BED and as ngsutilsj prints
// them.
//
//   - gene: the exons of all its transcripts; columns as ngsutilsj bam-count
//   - transcript: its own exons, counted by compatibility (gtf Fits)
//   - exon: each distinct exon of a gene, with the transcripts that carry it
func loadGtfFeatures(path string, tags []string, level string, incompat bool) ([]*countFeature, []string, error) {
	r, closeFn, err := openText(path)
	if err != nil {
		return nil, nil, err
	}
	defer closeFn()
	st, err := gtf.LoadStructures(r, tags)
	if err != nil {
		return nil, nil, fmt.Errorf("%s: %w", path, err)
	}

	// The gene's descriptive columns, in ngsutilsj's order: type and status
	// only when the file carries them.
	geneCols := func(g *gtf.GeneStructure) []string {
		out := []string{g.ID, g.Name}
		if st.HasType {
			out = append(out, g.Type)
		}
		if st.HasStatus {
			out = append(out, g.Status)
		}
		return out
	}
	geneHeader := []string{"gene_id", "gene_name"}
	if st.HasType {
		geneHeader = append(geneHeader, "gene_type")
	}
	if st.HasStatus {
		geneHeader = append(geneHeader, "gene_status")
	}
	loc := func(ref string, start, end int, s bed.Strand) []string {
		str := string(s)
		if s == bed.StrandNone {
			str = "*" // ngsutilsj's Strand.NONE
		}
		return []string{ref, strconv.Itoa(start), strconv.Itoa(end), str}
	}
	locHeader := []string{"chrom", "start", "end", "strand"}
	txIDs := func(g *gtf.GeneStructure) []string {
		ids := make([]string, len(g.Transcripts))
		for i, t := range g.Transcripts {
			ids[i] = t.ID
		}
		return ids
	}

	var feats []*countFeature
	var header []string
	switch level {
	case "gene":
		header = append(append(geneHeader, "transcript_ids"), locHeader...)
		for _, g := range st.Genes {
			// ngsutilsj lists a gene's transcripts from a HashMap.
			fields := append(geneCols(g), strings.Join(javaHashOrder(txIDs(g)), ","))
			f := &countFeature{ref: g.Ref, strand: g.Strand, blocks: toBlocks(g.ExonUnion()),
				fields: append(fields, loc(g.Ref, g.Start, g.End, g.Strand)...), reportIncompat: incompat}
			f.finish()
			if incompat {
				for _, t := range g.Transcripts {
					f.txs = append(f.txs, &txModel{tx: t})
				}
			}
			feats = append(feats, f)
		}
	case "transcript":
		header = []string{"transcript_id"}
		if st.HasTxName {
			header = append(header, "transcript_name")
		}
		if st.HasTxType {
			header = append(header, "transcript_type")
		}
		header = append(append(header, geneHeader...), locHeader...)
		for _, g := range st.Genes {
			for _, t := range g.Transcripts {
				f := &countFeature{ref: g.Ref, strand: g.Strand, blocks: toBlocks(t.Exons), byCompat: true}
				f.finish()
				f.txs = []*txModel{{tx: t, feat: f}}
				fields := []string{t.ID}
				if st.HasTxName {
					fields = append(fields, t.Name)
				}
				if st.HasTxType {
					fields = append(fields, t.Type)
				}
				f.fields = append(append(fields, geneCols(g)...), loc(f.ref, f.start, f.end, f.strand)...)
				feats = append(feats, f)
			}
		}
	case "exon":
		header = append(append(geneHeader, "transcript_ids"), locHeader...)
		for _, g := range st.Genes {
			// Each distinct exon, in position order, with its transcripts in
			// the order the file lists them.
			byExon := map[gtf.Interval][]string{}
			var exons []gtf.Interval
			for _, t := range g.Transcripts {
				for _, e := range t.Exons {
					if byExon[e] == nil {
						exons = append(exons, e)
					}
					byExon[e] = append(byExon[e], t.ID)
				}
			}
			slices.SortFunc(exons, func(a, b gtf.Interval) int {
				if a.Start != b.Start {
					return a.Start - b.Start
				}
				return a.End - b.End
			})
			for _, e := range exons {
				f := &countFeature{ref: g.Ref, strand: g.Strand, blocks: []countBlock{{e.Start, e.End}}}
				f.finish()
				fields := append(geneCols(g), strings.Join(byExon[e], ","))
				f.fields = append(fields, loc(f.ref, f.start, f.end, f.strand)...)
				feats = append(feats, f)
			}
		}
	default:
		return nil, nil, fmt.Errorf("--level must be gene, transcript or exon, not %q", level)
	}
	return feats, header, nil
}

func toBlocks(xs []gtf.Interval) []countBlock {
	out := make([]countBlock, len(xs))
	for i, x := range xs {
		out[i] = countBlock{x.Start, x.End}
	}
	return out
}

// newTxModel builds a transcript from exon intervals, for tests and callers
// that do not come through a GTF.
func newTxModel(exons []countBlock, owner *countFeature) *txModel {
	ivs := make([]gtf.Interval, len(exons))
	for i, e := range exons {
		ivs[i] = gtf.Interval{Start: e.start, End: e.end}
	}
	return &txModel{tx: &gtf.TranscriptStructure{Exons: gtf.MergeIntervals(ivs)}, feat: owner}
}
