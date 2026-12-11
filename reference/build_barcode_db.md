# Build a cleaned, taxonomy-aware barcode database

An in-memory convenience workflow: optionally download frozen NCBI
records, extract barcodes, align taxonomy to original accessions, clean
each marker, then dereplicate within each marker and biological lineage.
No sequence deduplication is performed before cleaning: cross-taxonomic
identical references remain visible to the ambiguity checks.

## Usage

``` r
build_barcode_db(
  x = NULL,
  term = NULL,
  taxonomy,
  forward = NULL,
  reverse = NULL,
  method = c("primers", "hmm", "itsx"),
  marker = NULL,
  extraction_args = list(),
  reference = NULL,
  contaminants = NULL,
  identity = 100,
  coverage = 100,
  level = "genus",
  require = NULL,
  rescue = TRUE,
  exclude_self = FALSE,
  engine = c("native", "blast"),
  threads = 1,
  max_hits = 100,
  dereplicate = TRUE,
  derep_rank = "species",
  both_strands = TRUE,
  containment = FALSE,
  derep_args = list(),
  outdir = NULL,
  prefix = "barcodes",
  write_extraction_failures = FALSE,
  overwrite = FALSE,
  download_file = NULL,
  download_args = list(),
  verbose = TRUE
)
```

## Arguments

- x:

  Local FASTA path (plain or gzip) or named DNA vector. Empty inputs are
  allowed. IDs must be unique, nonempty FASTA tokens; literal pipes are
  preserved, not interpreted as accession delimiters.

- term:

  NCBI search term. Supply exactly one of \`x\` and \`term\`.

- taxonomy:

  Taxonomy source(s) accepted by \[clean_reference()\]. Local tables are
  first normalized with \[normalize_taxonomy()\]. Lookups always use
  original raw accessions, never generated \`accession\|marker\` IDs.

- forward, reverse:

  Equally sized primer vectors, preferably named with matching marker
  labels.

- method:

  Extraction method: \`"primers"\`, \`"hmm"\` or \`"itsx"\`.

- marker:

  Optional marker labels; otherwise inferred by the extractor.

- extraction_args:

  Named list of additional \[extract_barcodes()\] arguments, e.g.
  \`list(min_length = 100, max_mismatches = 0)\`.

- reference, contaminants:

  FASTA paths or named DNA vectors; alternatively named lists of these,
  one entry per marker. \`NULL\` contaminants skip that search. Explicit
  empty reference databases produce no-match decisions.

- identity, coverage, level, require, rescue, exclude_self, engine,
  threads, max_hits:

  Cleaning arguments passed explicitly to \[clean_reference()\].

- dereplicate:

  Run \[dereplicate_by_taxonomy()\] after cleaning?

- derep_rank, both_strands, containment:

  Taxonomy-aware dereplication settings. Markers are never merged with
  each other.

- derep_args:

  Named list of additional dereplication options (\`seed_length\`,
  \`verbose\`).

- outdir:

  Optional output directory. Files include clean, extracted and
  quarantine FASTAs, aligned taxonomy TSV, coordinates, audit and
  mapping TSVs. Empty outputs are written as well.

- prefix:

  Output basename, default \`"barcodes"\`.

- write_extraction_failures:

  Write an additional raw FASTA containing original inputs failing
  extraction for at least one marker? This is NOT the quarantine FASTA:
  quarantine contains extracted-but-cleaning-flagged barcodes only.
  Missing raw sequence values are written as empty entries.

- overwrite:

  Replace builder output files? Default \`FALSE\`.

- download_file:

  Raw NCBI FASTA destination, required with \`term\` unless \`outdir\`
  is set. Manifest/batch state remain available for resume.

- download_args:

  Named additional \[download_ncbi_sequences()\] arguments, e.g.
  \`list(max_records = 100, resume = TRUE)\`. No download is
  deduplicated.

- verbose:

  Print progress messages.

## Value

A list with \`sequences\` (also \`clean\`), \`taxonomy\`,
\`extraction\`, marker-wise \`cleaning\` and \`dereplication\`,
\`audit\`, \`map\`, \`quarantine\`, \`extraction_failures\`,
\`settings\` and \`files\`. Audit and map have exactly one row per
original accession/marker, in extraction order, including failures.
Audit includes the final reason, biological taxonomy, extraction and
cleaning reasons, and final representative. Map includes all originals
with \`NA\` representative for extraction/cleaning failures;
dereplicated records map directly to their retained representative.
Unknown ranks and taxids remain missing, never synthesized.

## Details

With \`reference = NULL\`, valid raw input sequences are the reference.
Self-support is not independent biological validation. The historical
cleaning defaults (\`rescue = TRUE\`, \`exclude_self = FALSE\`) are
preserved explicitly; use an independently curated reference for
validation. Self-exclusion compares ORIGINAL accessions, including for
multiple markers.

This builder holds raw records, extracted sequences and search results
in memory. It is not a streaming or sharded workflow. Large inputs
trigger a size warning; use a separately planned sharded workflow for
inputs larger than memory. HMM/ITSx extraction still needs the tools
documented by \[extract_barcodes()\]; primer extraction and the native
cleaner are R entry points without shell orchestration.
