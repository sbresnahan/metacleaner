# Building reference and contaminant databases

This guide builds plant ITS reference and contaminant databases from
NCBI GenBank and cleans a query database with them. The chunks are not
evaluated during vignette build; run them in order in a writable working
directory. Network retrieval requires the suggested packages `rentrez`
and `xml2`.

The cleaner compares each query sequence with a wanted **reference** set
and an optional unwanted **contaminant** set; see
[`vignette("metacleaner")`](https://seantbresnahan.com/metacleaner/articles/metacleaner.md)
for the definitions.

## 1. Setup

Keep an NCBI API key in your session environment as `ENTREZ_KEY`. The
retriever reads it from the environment and does not save it.

``` r

library(metacleaner)
stopifnot(requireNamespace("rentrez", quietly = TRUE),
          requireNamespace("xml2", quietly = TRUE))
dir.create("its_pilot", showWarnings = FALSE)
```

## 2. Download records with resumable, validated batches

This example downloads the first 200 records from each of two searches,
plant and non-plant, scoped to ITS annotations:

``` r

marker_term <- paste0(
  '(ITS1[All Fields] OR ITS2[All Fields] OR ',
  '"internal transcribed spacer"[All Fields] OR ',
  '"5.8S"[All Fields] OR "28S"[All Fields])')
scope <- 'AND ("1"[SLEN] : "20000"[SLEN]) NOT wgs[PROP] NOT tsa[PROP]'
terms <- c(
  plant = paste(marker_term, "AND Embryophyta[Organism]", scope),
  nonplant = paste(marker_term,
                   "AND Eukaryota[Organism] NOT Embryophyta[Organism]", scope))
raw_files <- file.path("its_pilot", paste0(names(terms), "_raw.fasta"))
names(raw_files) <- names(terms)

for (group in names(terms)) {
  download_ncbi_sequences(
    terms[[group]], raw_files[[group]],
    max_records = 200, batch_size = 100, resume = TRUE
  )
}
raw <- read_fasta(raw_files[["plant"]])
screen <- read_fasta(raw_files[["nonplant"]])
stopifnot(length(raw) > 0L, length(screen) > 0L)
```

Each download freezes accession.version identifiers in a manifest
(`.manifest.rds`) with an adjacent `.d` directory, writes validated
batches with checksums to the FASTA’s `.ncbi` directory, and publishes
the FASTA only after every batch is validated. To resume an interrupted
download, keep those files together and rerun with the same term,
`max_records`, `batch_size`, paths and `resume = TRUE`. A new search
scope needs new manifest and output paths. `time_limit` bounds each call
in wall-clock seconds and pauses at batch boundaries; the optional
`checkpoint` callback receives a progress list after each validated
batch.

## 3. Cache taxonomy offline

[`taxonomy_from_ncbi()`](https://seantbresnahan.com/metacleaner/reference/taxonomy_from_ncbi.md)
looks up the lineages of the accessions you pass and saves them to a
cache file for offline reuse:

``` r

ids <- unique(c(names(raw), names(screen)))
tax <- taxonomy_from_ncbi(
  ids, cache = file.path("its_pilot", "taxonomy_cache.rds")
)
tax_file <- file.path("its_pilot", "taxonomy.tsv")
write.table(tax, tax_file, sep = "\t", row.names = FALSE,
            quote = TRUE, na = "NA")
```

Ranks that NCBI does not report stay `NA`. A local taxonomizr SQLite
database or a plain lineage table can be used instead; see
[`?taxonomy_from_ncbi`](https://seantbresnahan.com/metacleaner/reference/taxonomy_from_ncbi.md)
and
[`?taxonomy_from_taxonomizr`](https://seantbresnahan.com/metacleaner/reference/taxonomy_from_taxonomizr.md).

## 4. Tidy the databases

[`build_reference_db()`](https://seantbresnahan.com/metacleaner/reference/build_reference_db.md)
applies length and duplicate filters and writes the finished FASTA.
Dereplicate the contaminant set if you like; leave the reference set
undereplicated so that identical sequences from different genera stay
visible to the ambiguity check.

``` r

build_reference_db(terms[["plant"]], file = "its_pilot/plant_reference.fasta",
                   min_length = 80)
build_reference_db(terms[["nonplant"]],
                   file = "its_pilot/nonplant_screen.fasta",
                   dereplicate = TRUE, min_length = 80)
```

Both builders run in memory; for a corpus larger than RAM, download and
clean in bounded batches in a separate script.

## 5. Clean a query database

``` r

result <- clean_reference(
  query        = "its2_database.fasta",
  reference    = "its_pilot/plant_reference.fasta",
  contaminants = "its_pilot/nonplant_screen.fasta",
  taxonomy     = "its_pilot/taxonomy.tsv",
  level        = "genus"
)
result
write_results(result, outdir = "its_pilot/cleaned")
```

Inspect `result$flagged` for the reason and the hit behind each removal.
[`?classify_queries`](https://seantbresnahan.com/metacleaner/reference/classify_queries.md)
documents the exact decision rules, including the quarantine of queries
whose reference hit list was truncated by the hit limit (raise
`max_hits` in
[`search_sequences()`](https://seantbresnahan.com/metacleaner/reference/search_sequences.md)
and rerun).

## 6. Dereplication as a separate step

``` r

tidy <- dereplicate("its_pilot/nonplant_screen.fasta")
```

[`dereplicate()`](https://seantbresnahan.com/metacleaner/reference/dereplicate.md)
keeps the first copy of every distinct sequence, counting a sequence and
its reverse complement as duplicates by default. Do not run it on a
reference database used by
[`clean_reference()`](https://seantbresnahan.com/metacleaner/reference/clean_reference.md):
identical sequences from different genera are the ambiguity signal.

## Attribution

The iterative profile-extraction and taxonomy-supervised dereplication
design is credited to Richardson, R.T., Sponsler, D.B., McMinn-Sauder,
H. and Johnson, R.M. (2019), *MetaCurator: A hidden Markov model-based
toolkit for extracting and curating sequences from
taxonomically-informative genetic markers*, Methods in Ecology and
Evolution, <https://doi.org/10.1111/2041-210X.13314>. metacleaner
implements the design independently in R; see the installed
`MetaCurator-NOTICE`.
