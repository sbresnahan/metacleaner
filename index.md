# metacleaner

### Automated curation of DNA barcode reference databases for metabarcoding and metagenomics

metacleaner retrieves DNA barcode records from NCBI GenBank, curates
them against reference and contaminant sequence sets, and writes cleaned
FASTA and taxonomy files with a full quarantine log. Reference databases
built from keyword searches contain contamination and incorrect labels,
and some sequences cannot be assigned unambiguously.

The cleaner flags a sequence if it

1.  matches a database of unwanted sequences (e.g. fungal ITS),
2.  has no match in a database of wanted sequences (e.g. plant ITS), or
3.  matches wanted sequences whose taxonomy disagrees with its own, or
    spans several taxa, at the chosen rank (genus by default).

Identical sequences shared across several genera are flagged as
ambiguous instead of being resolved to one genus.

All stages have R entry points. The built-in C++ cleaner requires no
external executables; `engine = "blast"` requires BLAST+. NCBI retrieval
requires the suggested R packages `rentrez` and `xml2` and internet
access.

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

## Output

| File | Contents |
|----|----|
| `<prefix>_clean.fasta` | kept sequences |
| `<prefix>_clean.tax` | their taxonomy (`taxid,accession,taxid,domain,...,species`; or QIIME-style with `tax_format = "lineage"`) |
| `<prefix>_flagged.tsv` | removed sequences: query taxonomy, the hit that caused removal, its taxonomy, and the reason |
| `<prefix>_summary.txt` | settings and counts per reason |

The table above describes
[`write_results()`](https://seantbresnahan.com/metacleaner/reference/write_results.md)
for the cleaner.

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
