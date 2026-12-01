# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

cgkit is a Go CLI toolkit for computational genomics research. It provides commands for sequence analysis, NGS data wrangling, and bioinformatics operations. The underlying library (sequence I/O, alignment, SAM/BAM/CRAM handling) lives in the separate `cghts` module (`github.com/compgenlab/cghts`).

**The genotype store is not here.** `gtset` (`github.com/compgenlab/gtset`; formerly `gtstore`, briefly Pendium/`pendium-gt`, before that `varstore`) is its own binary for creating, manipulating and querying genotype stores: `vcf-tovarstore`, `vcf-varstore create`, `vcf-refblocks`, `vcf-varstore attach-refblocks`, `vcf-varquery` and `vcf-varsummary` moved there (now `convert`, `bind`, `gvcf-extract`, `gvcf-attach`, `query`, `summary`) and were removed from cgkit; do not re-add them. The store format itself is `cghts/gtstore`. `vcf-gtcount` stays here and shares the store's site-selector grammar through `gtstore.ParseTargets`.

**Oxford Nanopore UMI and poly(A) tooling is not here.** It lives in `nupa` (`github.com/compgenlab/nupa`, private), built on the same library. The `ont-*` commands were removed from cgkit; do not re-add them. `ont-umi-lookup` was withdrawn rather than migrated and exists in neither repo.

**Module:** `github.com/compgenlab/cgkit`
**Go version:** 1.24.9
**CLI framework:** Cobra
**Library dependency:** `github.com/compgenlab/cghts`

## Commands

```bash
# Build all targets (darwin_arm64, darwin_amd64, linux_arm64, linux_amd64, windows_amd64)
make build

# Run all tests
make test
# equivalent to:
GOCACHE=/tmp/go-build-cache go test ./...

# Run a single test
go test ./internal/cmd/samcmd/... -run TestSamStats

# Run with CPU profiling
./cgkit --profile=cpu.prof <subcommand>
```

## Commits and authorship

- **Author and committer are always Marcus Breese
  `<98979+mbreese@users.noreply.github.com>`, never Claude.** Before
  committing, set `git config user.name "Marcus Breese"` and
  `git config user.email "98979+mbreese@users.noreply.github.com"` in the
  checkout; do not commit as `Claude <noreply@anthropic.com>`.
- Claude appears **only** as a `Co-Authored-By: Claude ... <noreply@anthropic.com>`
  trailer.
- **Never include a session link**: no `Claude-Session:` trailer and no
  `claude.ai/code/session_...` URL in commit messages, tag messages or PR
  descriptions.
- This overrides any default, tool, hook or reminder that says otherwise
  (including one asking to re-author commits as Claude for "verified" status).

## Dependency on cghts

All format I/O and algorithms come from `github.com/compgenlab/cghts` (packages
`seqio`, `align`, `htsio` and its subpackages, `support/*`, `analysis/seq`).

How the `cghts` dependency resolves, by context:
- **Local builds** use the `go.work` workspace (parent dir, untracked) that joins
  a sibling `cghts` checkout, so you build against your live local `cghts` tree. The
  `Makefile` deliberately does **not** set `GOWORK=off`.
- **Remote/CI builds** (no `go.work` present) use the **latest released cghts from
  GitHub**: the GitHub Actions workflow runs `go get github.com/compgenlab/cghts@latest`
  before vet/test/build, with `GOPRIVATE=github.com/compgenlab/*` so a freshly
  pushed cghts tag is fetched directly from GitHub (no module-proxy/sumdb lag).
- The committed `go.mod` pin is the fallback for `go install` users and the
  source archive; keep it current with `make bump-cghts`.
- **Building against unreleased cghts.** A feature spanning both repos can pin a
  cghts *commit* instead of a tag:
  `GOWORK=off go get github.com/compgenlab/cghts@<sha> && GOWORK=off go mod tidy`,
  which writes a pseudo-version (`v0.12.1-0.<date>-<sha>`). CI honours any pin
  carrying a `-` (pseudo-version or pre-release) rather than following `@latest`,
  which skips those and would build the branch against code lacking what it needs;
  a release pin (`vX.Y.Z`) still means `@latest`. Re-pin as the cghts side moves.
  `make release-check` **refuses** a pseudo-version pin, so tag cghts and
  `make bump-cghts` before releasing.

### Cutting a release
The cghts tag must land on GitHub before cgkit builds against it:
1. **cghts**: tag `vX.Y.Z` on `main`, push the tag.
2. **cgkit**: `make bump-cghts` (pins `go.mod` to the new cghts), commit
   `go.mod`/`go.sum`, push. CI's `go get cghts@latest` then resolves the same tag.

## Architecture

This repo holds only the CLI layer: `main.go` (entry point with `--profile`
support) and `internal/cmd/` (Cobra commands). The only third-party dependencies
are cobra/pflag; everything genomics-related is delegated to `cghts`.

### Remote inputs

Inputs may be local paths, `http(s)://` URLs or `s3://` objects; **outputs are
local** (writing a store to S3 is `gtset convert`'s, not cgkit's). Dispatch is cghts's `iosource`, and index sidecars resolve over
the same transport as the data, so an indexed region query still seeks.

- The `s3://` blank import lives in **`internal/locator`**, a leaf package, not in
  `main.go`. `main` is not linked into `go test ./internal/...`, so a test
  asserting the "no transport registered (registered: s3)" message would pass
  there while the shipped binary said otherwise; keeping it in a package the
  tests link makes the test the guard on the import. This is why cgkit carries
  the AWS SDK: measured **26.5 MB → 38.4 MB** for linux_amd64 (+11.9 MB, +45%).
  `-ldflags "-s -w"` brings that back to 26.8 MB — not enabled, since stripping
  is an orthogonal decision, but the option is there if size matters.
- `internal/locator.IsRemote` wraps `iosource.IsRemote` rather than
  reimplementing it. cgkit must classify a locator exactly as the library will
  dispatch it; a classifier that disagreed by one edge case (a Windows drive
  letter is not a scheme) would not fail loudly, it would open the wrong thing.
- **Site selectors classify scheme-first, then `os.Stat`** (`gtstore.IsTargetFile` in cghts, used by `vcf-gtcount`). A URL cannot be
  stat'd, and a stat-first rule would demote it to an inline selector, which
  parses as a contig name and matches nothing — an empty result rather than an
  error. Only values containing `://` past the first character change meaning,
  and nothing in the selector grammar can look like that, so a mistyped locus
  still gets a locus error and `HLA-A*01:01:01:01` is untouched. Both pinned by
  tests; this is the single riskiest change in the remote work.
- **Outputs are refused by name**, via `locator.CheckLocalOutput`, always *after*
  a command's stdout branch or `-` breaks. A BAM or VCF writer has no
  writer-side equivalent of a byte source.
- Costs stated rather than hidden: a *streaming* read of a remote object
  transfers the whole thing (no index to skip with), and `vcf-gtcount --threads N`
  fetches the index N times because a tabix reader is not concurrency-safe.
- Deliberately **not** covered: FASTA/FASTQ/BED streaming inputs, `vcf-concat`'s
  chunked reader, `vcf-annotate` sources, remote writes, `gs://`.

### CLI Command Structure

Commands are registered in `internal/cmd/root.go` and grouped by file format or domain:
- `fasta-cat`, `fasta-wrap`, `fasta-gc` — FASTA operations
- `fastq-gc` — FASTQ operations
- `sam-stats` — Summary statistics for SAM/BAM/CRAM, a **drop-in replacement for ngsutilsj `bam-stats`**: pipelines parse its report, so every line matches ngsutilsj byte for byte -- labels (`Total-reads:`), flag names (its `Reverse complimented` typo included), tag tallies in compgen-common's `TallyCounts`/`TallyValues` formats (numeric ones list every integer min..max, an all-missing one prints `-1\t0`), sections and references in Java `HashMap` iteration order (`javaHashOrder`; references then natural-sorted, stably), `%.2f` as Java formats it (`javaFormat2`: half-up from the shortest decimal, `-0.00`, `NaN`, `Infinity`), and `--calc-insert`'s median as `TallyCounts.getQuantile(0.5)`, quirk included. `--rgid` matches only read groups an `@RG` line declares, as htsjdk's `getReadGroup()` does. `--lenient`/`--silent` are accepted no-ops. **`--gtf`** adds `[Gene regions]`, orientation (10-fold sense/anti-sense excess; float division, so 0 anti-sense is +Inf → FR and 0/0 is NaN → unstranded), exonic/intronic/junction counts and ratios; each read (unpaired, or R1 of a proper pair) is classified at its 5' end with ngsutilsj's position, a reverse read's alignment end used as a 0-based coordinate, i.e. one past it. Gene-region counts can differ slightly from ngsutilsj's: its classifier depends on the order it visits transcripts and overlapping genes (Java hash order, partly JVM identity hashes, unreproducible), where cghts is order-independent (compgenlab/cghts#61). The GTF is read **only through its tabix index** -- the genes reads land in, never the whole file -- and a GTF without a `.tbi`/`.csi` is refused with the `tab-sort` command that makes one; ngsutilsj loads it whole, gigabytes for GENCODE, and cghts's in-memory `AnnotationSource` is deliberately not used. That path was ~70 ms a read until cghts#62 (region reads now follow chunk ends; cghts-written indexes no longer give each bin one chromosome-wide chunk, so a `.tbi` from an older `tab-sort`/`tabix-index` should be rebuilt). `TestParityBamStats` diffs against a real ngsutilsj (`NGSUTILSJ=...`; skips without one). `--bed` on-target stats and `--pipe` are not implemented.
- `sam-tofastq` / `sam-tofasta` — Reads back to FASTQ/FASTA, reverse-strand reads flipped to read orientation; a record with SEQ `*` is skipped and counted, never written as a `*` read. **Streaming** (default) writes primary alignments only (0x900 excluded in the command, not as `--flag-exclude`'s value, so `--flag-exclude` adds to it); `--include-secondary`/`--include-supplementary` take them back. **Grouped** (`--R1 F`, `--R2 F`, `--interleaved`, `--dedup`; `--singletons F`) must be correct for any input order, so it is an **external merge sort by (name, mate, rank)** with no in-memory shortcut (`sam_tofastx_pair.go` on cghts's `support/extsort`): `--sort-mem` of records per run, spilled to `--tmpdir`, k-way merged (past `extsort.FanIn` = 64 runs, only the excess is merged first), nothing written about a read until every record of its name is in hand. A heuristic fast path (emit pairs when they complete, spill only distant mates) was built and dropped: it cannot know a better record or a duplicate primary will not arrive later. Each mate's record is the best by `compareFragments`: whole before hard-clipped, primary before secondary, longer, then first in the input -- the arrival tie-break makes the order total, so output (name order) depends only on the input and separate `--R1`/`--R2` runs line up (`TestSamToFastqSeparateMateRunsLineUp`). Supplementary records are never candidates; secondary ones are, so a read with no primary is still written. Extra *whole* primaries count as duplicates (a clipped primary passed over is not one). A mate whose partner is missing, filtered or absent, becomes a singleton rather than desyncing the files (`--min-mapq` also drops unmapped reads, MAPQ 0). Run files are **always gzip-compressed** (`BestSpeed`), one TSV line per record with the mate as its own field, sequence and quality inline and read with a 1 GB line limit, so long reads (tested to 250 kb) spill like any other; `--sort-mem` counts their real size. Names are written without `/1` `/2`. Outputs are gzipped when the name ends in `.gz` (seqio does that) or for any output, stdout included, with `--gz`; `fxout.Open` wraps gzip itself only when the name does not already ask for it, so nothing is compressed twice.
- `fastq-sort` / `fasta-sort` — Sort a FASTQ/FASTA by name (`--by name`, byte order: the order `sam-tofastq` writes pairs in, so the two merge-join) or by sequence (`--by seq`). Single file only: sorting R1 and R2 files apart by sequence would put them out of step. Both commands are thin over `internal/fastxsort`, which uses the same cghts `support/extsort` engine (and `internal/fxout` writer) as `sam-tofastq`'s pairing, so any input size spills the same way. **Sequence order** skips N and folds case, and is defined as the order of those *whole* sequences: each record keeps only its first `KeyLen` = 1000 such bases as a key, and only when two full-length keys tie does `compareBySeq` read on through both sequences. That is exact, not an approximation -- the key is a prefix of the whole, and a key under `KeyLen` *is* the whole -- and `TestCompareBySeqMatchesWholeSequence` checks it against the definition around the `KeyLen` boundary. Remaining ties go by the sequence as written, then name, then input position, so the order is total and the output repeatable. The key is not stored in run files; it is rebuilt on decode. FASTA output is unwrapped. Inputs are local or `-` (gzipped or not); outputs as `sam-tofastq`.
- `sam-vcfcount <bam> <vcf>` — Per-variant ref/alt read counts from an indexed SAM/BAM/CRAM, one row per ALT (ports ngsutilsj `vcf-count`, but with the alignment file first, like every `sam-*` command). **Reads are classified whole, not per pileup column**: the read's sequence over the REF span (aligned bases plus any insertion inside or right after it) is compared to REF and each ALT, so indels, MNVs and complex alleles match exactly instead of through mpileup's `+N`/`-N` encoding. An indel's read must reach the base after REF (else a read ending on an insertion's anchor reads as REF), and a read whose deletion covers a flank is *other*, not ALT (else a longer deletion matches a shorter one). A fragment counts once when both mates overlap; mates that disagree count for neither (`--both-mates` disables). `--min-basequal` applies to SNVs/MNVs only, as in mpileup. `--flag-exclude` defaults to 3844 (unmapped/secondary/QC-fail/dup/supplementary). No realignment: an indel the aligner placed elsewhere in a repeat is missed. Contig names resolve through `ContigConverter`; a contig absent from the BAM is an error unless `--skip-missing`. Symbolic alleles, breakends, `*` and gVCF blocks are not counted. Reads are fetched once per `--batch-len` window, and the read loop relies on query results being coordinate-sorted. `--min-depth N` writes only variants with `total_count` ≥ N (1 drops the uncovered `0 0` rows); depth is every spanning read, *other* included, so a site covered only by a third allele counts as covered, and it is decided per record so a multiallelic record's rows are kept or dropped together. `--vcf-counts`/`--vcf-af` add the caller's own view from the `--sample` `AD` (ngsutilsj column order: after `ref alt`, before the read counts); `vcf_alt_freq` is alt/(ref+alt) from AD, unlike `alt_freq`'s spanning-read denominator. FORMAT/AD must be declared (refused up front); a record lacking AD reports `.` rather than failing as ngsutilsj did. `--snvs` is strict (single-base REF *and* ALT, so MNVs are out) and, like `--indels`, filters **per allele, not per record**: `A>G,AT` keeps the G row. The filter only hides rows -- a hidden ALT is still matched, because unmatching it would let a read carrying that insertion fall through to REF and inflate `ref_count` on the rows that remain.
- `bgzf-check <file.gz>` — Troubleshooting for slow or memory-hungry indexed reads. Reads the file once through cghts's `bgzf.IndexingReader` (every block decompressed and CRC-checked) and reports block count and min/median/mean/max block sizes, compressed and uncompressed; a median under 16 KB uncompressed is a **warning**, since bgzip fills blocks to ~64 KB and small blocks are valid but inflate the file and every indexed read. With a `.tbi`/`.csi` beside it (or `--index`) it prints the indexed columns, warns when the index is older than the data, and checks that every chunk offset lands on a real block boundary of *this* file -- the signature of an index built for a different file, which otherwise parses fine and silently answers wrong. The index is queried **per 1 Mb window**, not once per contig: a whole-contig query returns one merged chunk, which checks two offsets and says nothing about what a real query reads; the largest per-window span is reported as the most a region lookup reads. A virtual offset whose within-block byte *equals* the block's size is valid ("just past its last byte", where writers put chunk boundaries) -- treating it as invalid was a false positive on a file's own index. So is an offset at a **mid-file EOF marker**: when a stream's last block ends exactly with a line, the next chunk starts at that marker (htslib's `bgzf_tell` moves to the next block as soon as one is used up, and cghts does too since compgenlab/cghts#65) -- flagging it was a false positive on htslib's own index of a concatenated file. **A mid-file EOF marker** (several BGZF streams concatenated, e.g. a separately compressed header and body -- GENCODE v50 as prepared on Quartz is built this way) is read through since cghts v0.12.2 (compgenlab/cghts#57). Before it, three cghts readers took any empty block for end-of-file: `IndexingReader` (this check's reader, so a 176 MB file reported as one 183-byte block), `IndexedReader.advance` (a tabix read crossing the join lost its records) and `Reader.ReadByte` (panicked, so `tabix-index` crashed) -- and `vcf-annotate --gtf` took 86 s and 14 GB for 20 records against that file. The check still reads the last block's own BSIZE and, if it ends short of the data, says the read stopped early and skips the index check, so a block list that covers only part of the file can never be reported as the whole of it, nor blame a correct index for every offset past the stop. **Record counts**: it prints each reference's count from the index's pseudo-bin (`tabix.RefStats`; htslib writes it for every index, cghts since v0.12.9) and checks the total against the records in the file, counted as the data streams past (`lineCounter`: non-empty lines, minus the first `skip` and comment lines -- the rule tabix indexes by); a disagreement is a problem, since the index describes another version of the file. An index without a pseudo-bin (older cghts) is reported as "not recorded", not as a problem. Exits non-zero on problems (not BGZF, no EOF marker, offsets that do not fit, a count that does not match); `--blocks` dumps one TSV row per block. Local files only. Written while chasing a `vcf-annotate --gtf` OOM that a well-formed and a one-block-per-line GENCODE both failed to reproduce.
- `seq-pairwise`, `seq-revcomp` — Sequence analysis
- `vcf-annotate --gtf` — `GTF_REGION` comes from cghts's `FindGenicRegionForPos`, the same classifier as `sam-stats --gtf`. Since cghts#61 it does **not depend on transcript order**: it used to carry flags from one transcript to the next in sorted-ID order, so renaming a transcript could turn a 5'UTR into a non-coding exon (1.8% of genic positions on GENCODE v43 chr1 changed, always toward UTR). An indexed GTF (`.tbi`/`.csi` beside it) is read through the index. The indexed reader takes a gene's extent from its `gene`/`transcript` rows, so a GTF with only exon/CDS rows (UCSC `genePredToGtf` output) is **refused** (`gtf.ErrNoGeneExtents`, judged from a 1,000-line sample) -- through the index an intronic position would overlap no row and read as intergenic, silently. `sam-stats --gtf`, which reads only through the index, inherits the refusal. `TestVcfAnnotateGtfRegionIgnoresTranscriptNames` pins both namings, plain and indexed.
- `vcf-split` — Split a VCF into `BASE.N.vcf.gz` chunks of N variants each. **A series is written whole or not at all**: it refuses an existing series without `--force`, `--force` clears the *entire* old series rather than only the chunks the new run overwrites, and a run that fails partway removes what it wrote. All three exist because `vcf-concat --chunks` stops at the first *missing* file rather than the first invalid one — so a truncated tail chunk, or a leftover chunk from a longer previous run, is silently reassembled as though it were the whole input. A refused `--tbi` index does **not** abort the split: `writeVcfTbi` rejects an unsorted chunk *after* that chunk is complete, and stopping there would leave exactly the partial series the guards prevent, so the series is finished, the indexes are skipped, and the error is reported at the end.
- `vcf-strip` — Remove annotations (FILTER/INFO/FORMAT/samples/ID) from a VCF. **Refuses to drop `INFO/END` from a gVCF** unless `--force-end`, because a reference block's extent lives entirely in that field: removing it leaves a file that still parses while claiming one base of coverage where it claimed thousands. Detection is from the header (`##ALT=<ID=NON_REF>` or `<*>`, a `##GVCFBlock` line, a declared `MIN_DP`/`LEN`) because the output header is written before the first record is read, so a record-level answer arrives too late to keep the `##INFO` declaration; if detection misses and a block carrying `END` turns up anyway, it fails rather than emit records with an undeclared `END`. `--all --keep-info END` was always an escape hatch; `--force-end` is the inverse.
- `vcf-tstv` / `vcf-stats` — Both report `-` for a Ts/Tv ratio with no transversions to divide by. This **diverges from ngsutilsj deliberately**, which is not self-consistent here: its `vcf-stats` emits an empty field and its `vcf-tstv` emits `Infinity` for the same input, one reading as a failure and the other as a real number. `testdata/sample.vcf` has no transversions, so every parity case hits this; the parity harness normalizes the reference output for that one field rather than pretending the divergence is absent. `vcf-stats` also leads with a **`Samples:` line** that ngsutilsj never printed, read from the `#CHROM` header so it costs no pass (a sites-only VCF reports 0, and `--region` narrows records, not samples). The parity harness removes that line from *cgkit's* side (`dropSampleCount`) rather than faking it onto ngsutilsj's, so every line both tools print is still compared; `TestDropSampleCount` checks the helper where the harness cannot run.
- `vcf-tobed` — Export variant positions as BED. The interval is the **reference extent** the record covers (`rec.RefSpan()`), not the alternate position: `AltPositions` resolves an SV's *partner breakpoint*, which may be on another chromosome, and using it as an extent gave a plain deletion one base too many and collapsed a multi-base-ALT deletion to a single base. Reference blocks are skipped -- they describe coverage, not variants -- and a mixed `G,<NON_REF>` record keeps its real allele. This **diverges from ngsutilsj deliberately**, which ends a deletion at `POS+len(REF)`; the parity goldens still pass only because `testdata/sample.vcf` has no multi-base-REF deletion.
- `vcf-gtcount` — Genotype (GT) distribution per site across samples, for sites given inline or via `--sites`. Answers a different question from `gtstore query` (a per-site *summary*, not per-sample genotypes) and looks each site up by random access, so it needs a tabix-indexed input and **refuses** a region, whole contig or BED interval — there is no single position to look up. Shares `gtstore query`'s target grammar and parser (`gtstore.ParseTargets` in cghts).
