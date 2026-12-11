# Building reference and contaminant databases

This guide uses the supplied PCR1 primer pairs to build separate
ITS1/ITS2 products with an accession-level audit. All examples are
deliberately stay unevaluated in knitr, so building this vignette never
downloads records, launches external tools or promises simulation
results. Run the chunks in order in a writable working directory. The
bounded network example is a reproducible pilot recipe, never a
completed worldwide database.

The cleaner compares candidates with a wanted **reference** and an
optional unwanted **screening** set. A taxonomic disagreement, shared
barcode or incomplete hit list is a reason to quarantine, not proof that
a genotype was mislabeled. A broad non-plant search can include
unresolved environmental eukaryotes; inspect their taxonomy before
treating them as definitive negatives.

## 1. Setup and the supplied PCR1 primers

Primer extraction and native cleaning need no external executables.
Network retrieval needs `rentrez` and `xml2`; install them separately if
needed. Keep an optional NCBI API key in your private session
environment as `ENTREZ_KEY`, not in this document, scripts, version
control or logs. The sequence retriever passes it per request and does
not save it.

``` r

library(metacleaner)
stopifnot(requireNamespace("rentrez", quietly = TRUE),
          requireNamespace("xml2", quietly = TRUE))
dir.create("its_pilot", showWarnings = FALSE)

# Synthesized 5'-to-3' sequences, including the reverse primers.
forward <- c(ITS1 = "GGAAGKARAAGTCGTAACAAGG",
             ITS2 = "CAWCGATGAAGAACGYAGC")
reverse <- c(ITS1 = "GCGTTCAAAGAYTCGATGRTTC",
             ITS2 = "RGTTTCTTTTCCTCCGCTTA")
```

These are PCR1 u-1/u-2 and u-3/u-4, respectively. PCR2 adapters and PCR3
indices are not part of biological reference sequences. There is no
fixed 310-bp cutoff. The primer extractor removes primer sites, searches
both strands, permits at most two substitutions per primer by default
and no indels, and requires the final three 3’ bases of each primer to
match. IUPAC-degenerate primer bases match corresponding unambiguous
sequence bases; ambiguous sequence bases count as mismatches. Two
candidate pairs are enough to flag ambiguous boundaries, even if only
one has the preferred length. These safeguards describe sequence
compatibility only.

## 2. Freeze a bounded search and retain resumable raw downloads

This example scopes NCBI Nucleotide records to ITS-related annotations,
length 1–20,000 nt, excluding WGS/TSA records. The non-plant set is
restricted to eukaryotes. The first 200 records from each search are
only a small, search-order-biased demonstration; they need not contain
complete primer sites or both markers. This does not mine whole genomes.

``` r

marker_term <- paste0(
  '(ITS1[All Fields] OR ITS2[All Fields] OR ',
  '"internal transcribed spacer"[All Fields] OR ',
  '"5.8S"[All Fields] OR "28S"[All Fields])')
scope <- 'AND ("1"[SLEN] : "20000"[SLEN]) NOT wgs[PROP] NOT tsa[PROP]'
plant_term <- paste(marker_term, "AND Embryophyta[Organism]", scope)
nonplant_term <- paste(marker_term,
                       "AND Eukaryota[Organism] NOT Embryophyta[Organism]", scope)
terms <- c(plant = plant_term, nonplant = nonplant_term)
raw_files <- file.path("its_pilot", paste0(names(terms), "_raw.fasta"))
names(raw_files) <- names(terms)
manifests <- paste0(raw_files, ".manifest.rds")
names(manifests) <- names(terms)
limit <- 200L
batch <- 100L

for (group in names(terms)) {
  freeze_ncbi_manifest(terms[[group]], manifests[[group]],
                       max_records = limit)
  download_ncbi_sequences(
    terms[[group]], raw_files[[group]], manifest = manifests[[group]],
    max_records = limit, batch_size = batch, resume = TRUE
  )
}
raw <- read_fasta(raw_files[["plant"]])
screen <- read_fasta(raw_files[["nonplant"]])
stopifnot(length(raw) > 0L, length(screen) > 0L)
```

Keep each manifest `.rds` **and its adjacent `.d` directory**, together
with the raw FASTA’s `.ncbi` batch-state directory. Identifiers are
frozen as accession.version values before sequences are fetched;
sequence lengths, identities and batch checksums are validated before
publishing the final FASTA. On interruption, rerun the loop with exactly
the same search term, `max_records`, download `batch_size`, manifest and
output paths. `resume = TRUE` reuses validated raw batches, not the
count of records in an arbitrary existing FASTA. A new scope requires a
new manifest/output. Do not use cleaned or deduplicated output as
retrieval state. Retain sufficient local temporary disk for final
assembly.

The older
[`build_reference_db()`](https://seantbresnahan.com/metacleaner/reference/build_reference_db.md)
remains a download-and-tidy convenience function; it is not the
extract/clean/taxonomy-aware builder below. It retains its raw
manifest/batch state even when `keep_download = FALSE`. Its
`dereplicate = TRUE` is sequence-only deduplication and is not suitable
for preserving reference taxonomic ambiguity.

## 3. Cache taxonomy without inventing ranks

Taxonomy is attached to original accessions, not to generated
multi-marker IDs. Save a local table/cache so subsequent builds can run
offline. For an already curated reference, include all of its accession
IDs in `ids` as well. A local table or taxonomizr SQLite database may be
used instead of NCBI.

``` r

ids <- unique(c(names(raw), names(screen)))
tax <- taxonomy_from_ncbi(
  ids, cache = file.path("its_pilot", "taxonomy_cache.rds")
)
tax <- normalize_taxonomy(tax, ids = ids)
tax_file <- file.path("its_pilot", "taxonomy.tsv")
write.table(tax, tax_file, sep = "\t", row.names = FALSE,
            quote = TRUE, na = "NA")
```

Unknown biological ranks and taxids remain missing. Missing
genus/species names must not be replaced with accessions or parent-rank
names to make records appear resolved.

## 4. One R entry point: extraction, cleaning, then dereplication

The example deliberately uses the raw plant corpus as its reference and
excludes the same original accession from supporting itself; this is a
corpus-consistency check. For independent evidence, replace `reference`
with a separately curated database and supply its taxonomy. Self
exclusion does not eliminate support from near-duplicate records in the
same source corpus.

``` r

db <- build_barcode_db(
  x = raw_files[["plant"]], taxonomy = tax_file,
  forward = forward, reverse = reverse, method = "primers",
  extraction_args = list(max_mismatches = 2L, min_length = 1L,
                         max_length = Inf),
  reference = raw_files[["plant"]],
  contaminants = raw_files[["nonplant"]],
  identity = 100, coverage = 100, level = "genus",
  rescue = FALSE, exclude_self = TRUE, engine = "native",
  threads = 1L, max_hits = 1000L,
  dereplicate = TRUE, derep_rank = "species",
  both_strands = TRUE, containment = FALSE,
  outdir = file.path("its_pilot", "built"),
  prefix = "plant_ITS", write_extraction_failures = TRUE
)
table(db$audit$stage, db$audit$reason)
db$files
```

The historical defaults are `rescue = TRUE` and `exclude_self = FALSE`;
the example overrides both. Rescue can retain a candidate supported only
by a lower-scoring same-genus hit. Inspect `self_only` and `rescued` in
marker-wise cleaning status; a self-only match is not validation. With
`reference = NULL` the builder uses valid raw inputs as its reference.
Setting `rescue = FALSE` alone does not exclude self matches.

The 100% identity/100% query-coverage setting is a historical baseline,
not an optimized read-assignment rule or a measured 99% precision claim.
Threshold calibration and leakage-controlled simulations are separate
work; no simulation outcomes are asserted here.

### Audit and marker-wise outputs

``` r

db$extraction$coordinates
db$extraction$flagged
db$audit
db$map
lapply(db$cleaning, function(z) z$status)
lapply(db$dereplication, function(z) z$ambiguous_groups)

# Explicit marker-specific exports; the builder's combined multi-marker
# FASTA uses accession|marker IDs. Join via audit fields, not string splitting.
for (m in c("ITS1", "ITS2")) {
  kept_ids <- db$taxonomy$id[db$taxonomy$id %in%
    db$audit$representative[db$audit$marker == m]]
  quarantined_ids <- db$audit$output_id[
    db$audit$marker == m & db$audit$stage == "cleaning"]
  quarantined_ids <- intersect(quarantined_ids, names(db$quarantine))
  write_fasta(db$sequences[kept_ids],
              file.path("its_pilot", paste0(m, "_clean.fasta")))
  write_fasta(db$quarantine[quarantined_ids],
              file.path("its_pilot", paste0(m, "_quarantine.fasta")))
  write.table(db$taxonomy[match(kept_ids, db$taxonomy$id), , drop = FALSE],
              file.path("its_pilot", paste0(m, "_taxonomy.tsv")),
              sep = "\t", row.names = FALSE, quote = TRUE, na = "NA")
}
```

Coordinates are 1-based inclusive on the original raw sequence, with
start \<= end, a strand field, primer mismatch counts and support
method. Multiple primer-pair evidence rows can occur for an ambiguous
extraction. Audit/map have exactly one row per original accession/marker
and retain failures as well as direct mappings to final representatives.

Builder outputs are `_clean.fasta`, `_taxonomy.tsv`, `_extracted.fasta`,
`_quarantine.fasta`, `_audit.tsv`, `_map.tsv` and `_coordinates.tsv`.
Quarantine contains extracted barcodes that fail cleaning. Extraction
failures (including ambiguous boundaries) are recorded separately in
coordinates/audit and optionally `_extraction_failed_raw.fasta`, which
contains original raw records. One raw record may pass one marker and
fail another; empty outputs are valid. Reusing an output prefix requires
an explicit `overwrite = TRUE`; raw retrieval state is separate.

Known hit-limit truncation is flagged as
`"incomplete reference evidence (hit limit)"`; increase `max_hits` and
rerun, since a truncated same-genus subset does not establish agreement.
For user-supplied hit tables, preserve completeness metadata as
described in
[`?classify_queries`](https://seantbresnahan.com/metacleaner/reference/classify_queries.md).
One reported hit cannot rule out an equally good hit from another genus.

## 5. Taxonomy-aware deduplication as a separate step

``` r

# Split first: an identical string from two markers is not one barcode.
dedup <- setNames(lapply(c("ITS1", "ITS2"), function(m) {
  ids <- intersect(names(db$sequences),
                   db$audit$representative[db$audit$marker == m])
  dereplicate_by_taxonomy(
    db$sequences[ids],
    db$taxonomy[match(ids, db$taxonomy$id), , drop = FALSE],
    rank = "species", both_strands = TRUE, containment = FALSE
  )
}), c("ITS1", "ITS2"))
lapply(dedup, function(z) z$map)
lapply(dedup, function(z) z$ambiguous_groups)
```

Exact indexed deduplication merges only records with matching normalized
taxid and all seven lineage fields, requiring a positive taxid or
resolved genus/species lineage. Unresolved records remain separate.
`rank` is a resolution requirement, not permission to merge distinct
species. Cross-taxon identical sequences remain visible. Optional
`containment = TRUE` is also within-lineage and maps directly to a
retained representative. It does not turn ambiguous shared sequences
into resolved identifications. The unified builder always keeps markers
separate; when dereplicating mixed-marker data yourself, split by marker
first.

## 6. Optional profile engines: auxiliary predictions

These calls are not run by knitr. Install the executables separately and
put them on `PATH`, or supply their paths. Missing tools are errors only
when the corresponding method is requested.

``` r

# Supply actual curated, pretrimmed seeds and local input records.
stopifnot(file.exists("curated_rbcL_seeds.fasta"),
          file.exists("rbcL_raw.fasta"))
hmm <- extract_barcodes(
  "rbcL_raw.fasta", method = "hmm", marker = "rbcL",
  seeds = "curated_rbcL_seeds.fasta",
  iterations = c(1L, 1L), coverage = c(1, 0.98),
  max_exemplars = 100L, threads = 1L,
  mafft = "mafft", hmmbuild = "hmmbuild", nhmmer = "nhmmer"
)
hmm$coordinates
hmm$diagnostics
```

MAFFT aligns training examples; HMMER builds/searches a nucleotide
profile on both strands. Coverage is the aligned model span divided by
the HMM `LENG`, never the target sequence length. Anchor seeds remain in
the bounded training set. Profile coordinates are not evidence that both
PCR1 binding sites exist.

``` r

its_regions <- extract_barcodes(
  raw_files[["plant"]], method = "itsx",
  marker = c("ITS1", "ITS2"), organism = "T", threads = 1L,
  itsx = "ITSx"
)
its_regions$coordinates
```

`organism = "T"` restricts ITSx to its Tracheophyta profiles and is only
an example, not complete land-plant/non-target screening; use the
appropriate profile selection for the biological scope. ITSx and its own
dependencies must be installed. Verify real version-specific positions
and strand output before relying on the wrapper. A numeric region
interval alone does not establish completeness: inspect ITSx
problem/partial-region annotations and whether both flanking boundaries
were detected, which are not represented by the wrapper’s generic
`extracted` status. HMM/ITSx results carry distinct support labels and
should remain auxiliary to primer-defined amplicons.

## 7. Memory, reproducibility and attribution

[`build_barcode_db()`](https://seantbresnahan.com/metacleaner/reference/build_barcode_db.md)
holds raw sequences, extracted products and search results in RAM. It
and
[`build_reference_db()`](https://seantbresnahan.com/metacleaner/reference/build_reference_db.md)
are not streaming/sharded full-corpus pipelines. For large databases use
a separate, explicitly planned script with bounded retrieval/search
shards, global cross-taxon checks and retained provenance. Freezing a
manifest does not make an in-memory builder suitable for every corpus
size. Save package/tool versions, taxonomy snapshot, primer settings,
manifests and accession maps; these examples make no claim of a finished
full build or benchmark.

The iterative HMM-extraction and taxonomy-supervised dereplication
design is credited to Richardson, R.T., Sponsler, D.B., McMinn-Sauder,
H. and Johnson, R.M. (2019), *MetaCurator: A hidden Markov model-based
toolkit for extracting and curating sequences from
taxonomically-informative genetic markers*, Methods in Ecology and
Evolution, <https://doi.org/10.1111/2041-210X.13314>. metacleaner
implements a new, independently written R workflow; it bundles none of
the upstream scripts and claims no exact equivalence. The comparison
source is MetaCurator commit `c01772e779001ccb71904e8457fca32c9bd55859`;
its repository supplies GNU GPL version 3. See the installed
`MetaCurator-NOTICE`.
