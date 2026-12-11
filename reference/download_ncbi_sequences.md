# Download sequences from NCBI GenBank

Downloads all NCBI Nucleotide records that match a search term (written
exactly as you would type it on the NCBI website) to a FASTA file, in
batches. Requires an internet connection and the suggested packages
rentrez and xml2.

## Usage

``` r
download_ncbi_sequences(
  term,
  file,
  batch_size = 500,
  max_records = Inf,
  resume = FALSE,
  api_key = Sys.getenv("ENTREZ_KEY"),
  verbose = TRUE,
  manifest = paste0(file, ".manifest.rds"),
  retries = 4L,
  time_limit = Inf,
  checkpoint = NULL
)
```

## Arguments

- term:

  NCBI Nucleotide search term, e.g. \`'(ITS2) AND
  Embryophyta\[Organism\] AND ("0"\[SLEN\] : "10000"\[SLEN\])'\`.

- file:

  Output FASTA file.

- batch_size:

  Records per validated local batch (max 10000). Default 500. Transport
  requests may be smaller to bound request URL sizes.

- max_records:

  Maximum number of records to download. Default: all.

- resume:

  Resume from validated, manifest-bound batch files, never by counting
  or appending to an existing FASTA. If \`FALSE\` (default), existing
  output or batch state is an error.

- api_key:

  Optional NCBI API key. Defaults to the \`ENTREZ_KEY\` environment
  variable.

- verbose:

  Print progress. Default \`TRUE\`.

- manifest:

  Frozen accession.version manifest RDS path. Defaults to \`paste0(file,
  ".manifest.rds")\`. Its adjacent \`.d\` directory must be kept. An
  existing manifest must match \`term\` and \`max_records\` exactly.

- retries:

  Maximum attempts per request, including malformed responses. Default
  4.

- time_limit:

  Non-negative elapsed wall-clock seconds per call, or \`Inf\`
  (default). This is a cooperative limit, checked at validated batch
  boundaries, including accession-manifest freezing. At least one new
  batch (or pending finalization) is allowed per call, even with \`0\`.
  Requests, retries, validation of existing state, callbacks and final
  FASTA assembly are not interrupted and can overrun the limit.

- checkpoint:

  Optional function of one argument, a progress list. Called after a new
  batch and its checksum receipt have been atomically published, and
  after manifest/output finalization. Errors propagate without deleting
  validated state; callbacks should be idempotent. No callback is made
  for unvalidated data or merely reused batches.

## Value

On completion, the number of records in \`file\`, invisibly (including
when bounded options are used). On a time-limit pause, an invisible
\`ncbi_retrieval_progress\` list as described above, with \`complete =
FALSE\`. A partial FASTA is never published.

## Details

Large downloads can take a long time. If a download is interrupted, run
the same command again with \`resume = TRUE\` to continue where it
stopped. An NCBI API key (free, see
\<https://account.ncbi.nlm.nih.gov/\>) makes downloads faster.

Download batches and completion checksums are retained beside \`file\`
in a \`.ncbi\` directory. The output is assembled locally and published
only after every batch is validated; sequence XML supplies accession
versions and declared lengths, so truncated sequence data are rejected.
Resume uses frozen versions even if the live search has changed and
requires the same \`batch_size\`. Allow local temporary disk space for
the entire FASTA; no output or manifest is ever opened in append mode.

Progress lists have \`phase\` (\`"manifest"\` or \`"download"\`),
\`complete\` (whether this public operation finished),
\`manifest_ready\`, \`index\` and \`batches\` (1-based batch frontier
and phase batch total), \`count\` (records in the current batch, zero
for finalization), \`completed\` and \`total\` (records in this phase),
\`elapsed\` seconds, \`reason\` (\`"batch"\`, \`"complete"\` or
\`"time_limit"\`), and \`freeze_id\`/\`dataset_id\` identities.
\`paths\` contains absolute \`file\`, \`manifest\`, \`manifest_data\`
(the \`.d\` directory), \`state\`, \`batch\`, \`receipt\`, and
\`progress\` RDS paths; inapplicable paths are \`NULL\`. The progress
RDS is saved before the callback is invoked.

## See also

\[build_reference_db()\]

## Examples

``` r
# \donttest{
if (requireNamespace("rentrez", quietly = TRUE)) {
  out <- tempfile(fileext = ".fasta")
  try(download_ncbi_sequences("Malus[Organism] AND ITS2", out, max_records = 20))
}
#> NCBI search found 399 record(s); freezing a manifest for 20.
#> Manifest frozen: 20 accession.version record(s).
#>   batch 1 / 1 (20 / 20 records)
#> Published /tmp/Rtmp4AJl5c/file1c9640eeae16.fasta with 20 record(s).
# }
```
