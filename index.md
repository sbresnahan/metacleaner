# metacleaner

### Automated curation of DNA barcode reference databases for metabarcoding and metagenomics

metacleaner retrieves DNA barcode records from NCBI GenBank, extracts
barcode regions with supplied PCR primer pairs, curates them against
reference and contaminant sequence sets, dereplicates within biological
lineages, and writes cleaned FASTA and taxonomy files with a full
quarantine log. Reference databases built from keyword searches contain
contamination and incorrect labels, and some sequences cannot be
assigned unambiguously.

The cleaner flags a sequence if it

1.  matches a database of unwanted sequences (e.g. fungal ITS),
2.  has no match in a database of wanted sequences (e.g. plant ITS), or
3.  matches wanted sequences whose taxonomy disagrees with its own, or
    spans several taxa, at the chosen rank (genus by default).

Identical sequences shared across several genera are flagged as
ambiguous instead of being resolved to one genus.

All stages have R entry points. Primer extraction and taxonomy-aware
dereplication are pure R. Optional HMM extraction calls separately
installed MAFFT and HMMER (`mafft`, `hmmbuild`, `nhmmer`); ITSx
extraction calls ITSx and its dependencies; `engine = "blast"` requires
BLAST+. None is installed automatically, and none is required for native
cleaning. NCBI retrieval requires the suggested R packages `rentrez` and
`xml2` and internet access.

## Installation

Install from CRAN:

``` r

install.packages("metacleaner", dependencies = TRUE)
```

If R reports that package ‘metacleaner’ is not available, it is still
under review at CRAN. Install it from GitHub instead:

``` r

install.packages("remotes")
remotes::install_github("sbresnahan/metacleaner", dependencies = TRUE)
```

Installing from GitHub compiles the package on your computer, so it
needs build tools:
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows, or
the Xcode command line tools on macOS (run `xcode-select --install` in
Terminal). Most Linux systems already have them.

## Quick start

``` r

library(metacleaner)

result <- clean_reference(
  query        = "ITS2_database.fasta",   # the database to clean
  reference    = "ITS_plants.fasta",      # sequences you want to keep (e.g. plants)
  contaminants = "ITS_nonplants.fasta",   # sequences you want to remove (e.g. fungi)
  taxonomy     = "ITS2_database.tax",     # or "ncbi" to look taxonomy up online
  level        = "genus",
  threads      = "auto"
)
result                                    # summary
write_results(result, outdir = "cleaned") # cleaned FASTA + taxonomy + report
```

To try it on the example data shipped with the package:

``` r

ex <- function(f) system.file("extdata", f, package = "metacleaner")
clean_reference(ex("query.fasta"), ex("reference.fasta"), ex("contaminants.fasta"),
                taxonomy = ex("taxonomy.tax"))
```

## Building a database from NCBI

[`build_reference_db()`](https://seantbresnahan.com/metacleaner/reference/build_reference_db.md)
downloads the records for a search term and writes a finished database
in one call:

``` r

term <- '(ITS2) AND Embryophyta[Organism] AND ("1"[SLEN] : "10000"[SLEN])'
build_reference_db(term, file = "plant_ITS2.fasta", min_length = 80)
```

### One-entry barcode workflow

Use the supplied PCR1 primers in synthesized 5’-to-3’ orientation,
including the reverse primers. Do not include PCR2 adapters or PCR3
indices.

``` r

forward <- c(ITS1 = "GGAAGKARAAGTCGTAACAAGG",
             ITS2 = "CAWCGATGAAGAACGYAGC")
reverse <- c(ITS1 = "GCGTTCAAAGAYTCGATGRTTC",
             ITS2 = "RGTTTCTTTTCCTCCGCTTA")

# Local input and taxonomy prepared as in vignette("building-databases").
db <- build_barcode_db(
  x = "plant_raw.fasta", taxonomy = "taxonomy.tsv",
  forward = forward, reverse = reverse, method = "primers",
  extraction_args = list(max_mismatches = 2L),
  reference = "plant_reference.fasta",
  contaminants = "nonplant_screen.fasta",
  identity = 100, coverage = 100, level = "genus",
  rescue = FALSE, exclude_self = TRUE, max_hits = 1000,
  dereplicate = TRUE, derep_rank = "species", containment = FALSE,
  outdir = "barcode_db", prefix = "plant_ITS",
  write_extraction_failures = TRUE
)
table(db$audit$stage, db$audit$reason)
```

[`build_barcode_db()`](https://seantbresnahan.com/metacleaner/reference/build_barcode_db.md)
extracts, cleans separately by marker, then dereplicates retained
barcodes; it never deduplicates the search reference before ambiguity
checks. Its defaults preserve historical cleaning (`rescue = TRUE`,
`exclude_self = FALSE`). With `reference = NULL`, the valid raw inputs
are also the reference, and self matches are reported through the
`self_only` status field.

Primer extraction searches both strands with IUPAC-degenerate primers,
at most two substitutions per primer by default, no indels, and an exact
match at each primer’s final three 3’ bases. Ambiguous reference bases
count as mismatches. Multiple candidate primer pairs are flagged, never
resolved by length or mismatch score. Primers are removed and no fixed
length cutoff is applied. Coordinates are 1-based inclusive on the
original input, with strand and separate forward/reverse mismatch
counts. HMM/ITSx support does not verify primer sites; retain
profile-only products as auxiliary predictions.

For a long-running download, call
[`download_ncbi_sequences()`](https://seantbresnahan.com/metacleaner/reference/download_ncbi_sequences.md)
directly. It freezes accession.version identifiers in a manifest before
fetching, validates every batch against checksums, and publishes the
FASTA only after all batches pass. To resume an interrupted download,
keep the manifest `.rds` and its adjacent `.d` directory together with
the FASTA’s `.ncbi` directory, and rerun with the same term,
`max_records`, `batch_size`, paths and `resume = TRUE`. An NCBI API key
speeds up downloads; set it in your environment as `ENTREZ_KEY`.
`time_limit` bounds each call in wall-clock seconds and pauses at batch
boundaries; the optional `checkpoint` callback receives a progress list
after each validated batch. Both builders run in memory, so retrieve and
clean a database larger than RAM in bounded batches in a separate
script.

Known truncated reference-hit lists are quarantined as
`"incomplete reference evidence (hit limit)"`. Increase `max_hits` and
rerun the affected search.

Use
[`dereplicate_by_taxonomy()`](https://seantbresnahan.com/metacleaner/reference/dereplicate_by_taxonomy.md)
instead of sequence-only
[`dereplicate()`](https://seantbresnahan.com/metacleaner/reference/dereplicate.md)
for taxonomically informative references. Exact sequences (optionally
reverse complements) merge only within the same resolved normalized
taxid and full lineage partition; unresolved records remain separate.
Optional containment is also within-lineage. Accession maps retain every
original, cross-taxon identical sequences remain visible, and missing
ranks stay missing.

Clean the finished database with
[`clean_reference()`](https://seantbresnahan.com/metacleaner/reference/clean_reference.md)
(Quick start above). Leave the reference database undereplicated: if two
genera share an identical sequence,
[`dereplicate()`](https://seantbresnahan.com/metacleaner/reference/dereplicate.md)
would keep only one copy and hide the ambiguity the cleaner is designed
to detect. Dereplicating the contaminant database is safe.

## Documentation

Full documentation, including all help pages and guides, is on the
package website: <https://seantbresnahan.com/metacleaner/>. The
companion web portal for browsing and downloading curated databases is
at <https://seantbresnahan.com/metacleaner-db>.

- [`vignette("metacleaner")`](https://seantbresnahan.com/metacleaner/articles/metacleaner.md):
  step-by-step guide, explanation of the settings and outputs, and how
  the old command-line options map onto the R arguments.
- [`vignette("building-databases")`](https://seantbresnahan.com/metacleaner/articles/building-databases.md):
  frozen downloads, supplied PCR1 primer pairs, the unified builder,
  audit/quarantine outputs and optional profiles.
- [`?clean_reference`](https://seantbresnahan.com/metacleaner/reference/clean_reference.md),
  [`?classify_queries`](https://seantbresnahan.com/metacleaner/reference/classify_queries.md)
  (exact decision rules) and
  [`?search_sequences`](https://seantbresnahan.com/metacleaner/reference/search_sequences.md)
  (search engine details).
- [`?build_reference_db`](https://seantbresnahan.com/metacleaner/reference/build_reference_db.md)
  and
  [`?download_ncbi_sequences`](https://seantbresnahan.com/metacleaner/reference/download_ncbi_sequences.md).
- [`?build_barcode_db`](https://seantbresnahan.com/metacleaner/reference/build_barcode_db.md),
  [`?extract_barcodes`](https://seantbresnahan.com/metacleaner/reference/extract_barcodes.md)
  and
  [`?dereplicate_by_taxonomy`](https://seantbresnahan.com/metacleaner/reference/dereplicate_by_taxonomy.md).

## Output

| File | Contents |
|----|----|
| `<prefix>_clean.fasta` | kept sequences |
| `<prefix>_clean.tax` | their taxonomy (`taxid,accession,taxid,domain,...,species`; or QIIME-style with `tax_format = "lineage"`) |
| `<prefix>_flagged.tsv` | removed sequences: query taxonomy, the hit that caused removal, its taxonomy, and the reason |
| `<prefix>_summary.txt` | settings and counts per reason |

The table above describes
[`write_results()`](https://seantbresnahan.com/metacleaner/reference/write_results.md)
for the cleaner. `build_barcode_db(outdir = ...)` instead writes
`_clean.fasta`, `_taxonomy.tsv`, `_extracted.fasta`,
`_quarantine.fasta`, `_audit.tsv`, `_map.tsv` and `_coordinates.tsv`.
Its audit and map contain one row per original accession/marker,
including failures. Quarantine holds extracted barcodes that cleaning
flagged; extraction failures and ambiguous boundaries live in the
coordinates/audit tables and, if requested, the separate
`_extraction_failed_raw.fasta`. A raw record can succeed for one marker
and fail for another. Empty output files are written too.

## MetaCurator attribution

The iterative profile-extraction and taxonomy-supervised dereplication
design is credited to
[MetaCurator](https://github.com/RTRichar/MetaCurator): Richardson,
R.T., Sponsler, D.B., McMinn-Sauder, H. and Johnson, R.M. (2019),
*MetaCurator: A hidden Markov model-based toolkit for extracting and
curating sequences from taxonomically-informative genetic markers*,
Methods in Ecology and Evolution,
<https://doi.org/10.1111/2041-210X.13314>. metacleaner implements the
design independently in R; see `inst/MetaCurator-NOTICE` for attribution
and license scope.

## Citation

If you use metacleaner in your research, please cite:

Crone, M., Boyle, N., Bresnahan, S.T., Biddinger, D., Grozinger, C.M.
(2023). More than mesolectic: Characterizing the nutritional niche of
*Osmia cornifrons*. Ecology and Evolution 13, e10640.
<https://doi.org/10.1002/ece3.10640>
