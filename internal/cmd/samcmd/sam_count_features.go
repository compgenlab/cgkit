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

// gtfGene and gtfTx collect a GTF's rows into genes and transcripts. Keys
// include the chromosome, as the cghts model's do, so a gene_id reused on
// another contig stays a separate gene.
type gtfGene struct {
	ref, id, name, biotype, status string
	strand                         bed.Strand
	start, end                     int // first row's extent, widened by exons
	txIDs                          []string
	txSeen                         map[string]bool
	exons                          []countBlock
	txs                            []*gtfTx
}

type gtfTx struct {
	gene         *gtfGene
	id, name, tt string
	exons        []countBlock
}

type gtfExon struct {
	gene  *gtfGene
	block countBlock
	txIDs []string
}

// loadGtfFeatures builds features at one level from a GTF streamed row by row
// (never as the full model, which is gigabytes for GENCODE). Coordinates in
// the output are 0-based starts and exclusive ends, as in BED and as ngsutilsj
// prints them.
//
//   - gene: every exon of every transcript; columns as ngsutilsj bam-count
//   - transcript: the transcript's exons
//   - exon: each distinct exon of a gene, with the transcripts that carry it
func loadGtfFeatures(path string, tags []string, level string, incompat bool) ([]*countFeature, []string, error) {
	r, closeFn, err := openText(path)
	if err != nil {
		return nil, nil, err
	}
	defer closeFn()

	var genes []*gtfGene
	geneByKey := map[string]*gtfGene{}
	var txs []*gtfTx
	txByKey := map[string]*gtfTx{}
	var exons []*gtfExon
	exonByKey := map[string]*gtfExon{}
	hasBiotype, hasStatus, hasTxName, hasTxType := false, false, false, false

	err = gtf.ScanFeatures(r, tags, func(row gtf.Feature) error {
		hasBiotype = hasBiotype || row.GeneType != ""
		hasStatus = hasStatus || row.GeneStatus != ""
		gkey := row.Ref + "\t" + row.GeneID
		g := geneByKey[gkey]
		if g == nil {
			g = &gtfGene{ref: row.Ref, id: row.GeneID, name: row.GeneName, biotype: row.GeneType,
				status: row.GeneStatus, strand: row.Strand, start: row.Start, end: row.End,
				txSeen: map[string]bool{}}
			geneByKey[gkey] = g
			genes = append(genes, g)
		} else {
			// RefSeq puts gene_biotype on the gene row only; backfill as the
			// cghts model does, whichever row comes first.
			if g.biotype == "" {
				g.biotype = row.GeneType
			}
			if g.status == "" {
				g.status = row.GeneStatus
			}
			if g.name == "" {
				g.name = row.GeneName
			}
		}
		if row.Type != "exon" {
			return nil
		}
		b := countBlock{row.Start, row.End}
		g.start, g.end = min(g.start, b.start), max(g.end, b.end)
		g.exons = append(g.exons, b)
		if row.TranscriptID == "" {
			return nil
		}
		if !g.txSeen[row.TranscriptID] {
			g.txSeen[row.TranscriptID] = true
			g.txIDs = append(g.txIDs, row.TranscriptID)
		}
		hasTxName = hasTxName || row.TranscriptName != ""
		hasTxType = hasTxType || row.TranscriptType != ""
		tkey := gkey + "\t" + row.TranscriptID
		t := txByKey[tkey]
		if t == nil {
			t = &gtfTx{gene: g, id: row.TranscriptID, name: row.TranscriptName, tt: row.TranscriptType}
			txByKey[tkey] = t
			txs = append(txs, t)
			g.txs = append(g.txs, t)
		}
		t.exons = append(t.exons, b)
		if level == "exon" {
			ekey := gkey + "\t" + strconv.Itoa(b.start) + "\t" + strconv.Itoa(b.end)
			e := exonByKey[ekey]
			if e == nil {
				e = &gtfExon{gene: g, block: b}
				exonByKey[ekey] = e
				exons = append(exons, e)
			}
			if !slices.Contains(e.txIDs, row.TranscriptID) {
				e.txIDs = append(e.txIDs, row.TranscriptID)
			}
		}
		return nil
	})
	if err != nil {
		return nil, nil, fmt.Errorf("%s: %w", path, err)
	}

	// The gene's descriptive columns, in ngsutilsj's order: biotype and status
	// only when the file carries them.
	geneCols := func(g *gtfGene) []string {
		out := []string{g.id, g.name}
		if hasBiotype {
			out = append(out, g.biotype)
		}
		if hasStatus {
			out = append(out, g.status)
		}
		return out
	}
	geneHeader := []string{"gene_id", "gene_name"}
	if hasBiotype {
		geneHeader = append(geneHeader, "gene_type")
	}
	if hasStatus {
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

	var feats []*countFeature
	var header []string
	switch level {
	case "gene":
		header = append(append(geneHeader, "transcript_ids"), locHeader...)
		for _, g := range genes {
			// ngsutilsj lists a gene's transcripts from a HashMap.
			fields := append(geneCols(g), strings.Join(javaHashOrder(g.txIDs), ","))
			f := &countFeature{ref: g.ref, strand: g.strand, blocks: slices.Clone(g.exons),
				fields: append(fields, loc(g.ref, g.start, g.end, g.strand)...), reportIncompat: incompat}
			f.finish()
			if incompat {
				for _, t := range g.txs {
					f.txs = append(f.txs, newTxModel(t.exons, nil))
				}
			}
			feats = append(feats, f)
		}
	case "transcript":
		header = []string{"transcript_id"}
		if hasTxName {
			header = append(header, "transcript_name")
		}
		if hasTxType {
			header = append(header, "transcript_type")
		}
		header = append(append(header, geneHeader...), locHeader...)
		for _, t := range txs {
			f := &countFeature{ref: t.gene.ref, strand: t.gene.strand, blocks: t.exons, byCompat: true}
			f.finish()
			f.txs = []*txModel{newTxModel(f.blocks, f)}
			fields := []string{t.id}
			if hasTxName {
				fields = append(fields, t.name)
			}
			if hasTxType {
				fields = append(fields, t.tt)
			}
			f.fields = append(append(fields, geneCols(t.gene)...), loc(f.ref, f.start, f.end, f.strand)...)
			feats = append(feats, f)
		}
	case "exon":
		header = append(append(geneHeader, "transcript_ids"), locHeader...)
		for _, e := range exons {
			f := &countFeature{ref: e.gene.ref, strand: e.gene.strand, blocks: []countBlock{e.block}}
			f.finish()
			fields := append(geneCols(e.gene), strings.Join(e.txIDs, ","))
			f.fields = append(fields, loc(f.ref, f.start, f.end, f.strand)...)
			feats = append(feats, f)
		}
	default:
		return nil, nil, fmt.Errorf("--level must be gene, transcript or exon, not %q", level)
	}
	return feats, header, nil
}

// newTxModel builds a transcript's structure from its exons (sorted and
// merged, so two exons that abut are one: a zero-length intron cannot be
// skipped).
func newTxModel(exons []countBlock, owner *countFeature) *txModel {
	f := &countFeature{blocks: slices.Clone(exons)}
	f.finish()
	return &txModel{exons: f.blocks, feat: owner}
}
