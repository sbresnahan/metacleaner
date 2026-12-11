# Extract barcode regions with primers or optional profile tools

Primers are supplied in their synthesized 5'-to-3' orientation,
including the reverse primer. Both strands are searched without indels.
Degenerate primer bases match the corresponding unambiguous reference
bases; ambiguous reference bases (including N) always count as
substitutions. The last three bases at each primer's 3' end must match.
Primers are removed from output. Multiple possible primer pairs are
quarantined, not resolved by length or mismatch count. At most two
candidate rows are retained as ambiguity evidence.

## Usage

``` r
extract_barcodes(
  x,
  forward = NULL,
  reverse = NULL,
  method = c("primers", "hmm", "itsx"),
  marker = NULL,
  min_length = 1L,
  max_length = Inf,
  ...
)
```

## Arguments

- x:

  Named character vector of DNA sequences, or a FASTA filename.

- forward, reverse:

  Primer sequences, or equally sized named vectors of primer sequences
  (one pair per marker). User-supplied primers are used verbatim, with
  no organism-specific or PCR-stage-specific replacement.

- method:

  Extraction method: primers, iterative nucleotide HMMs, or ITSx.

- marker:

  Marker label(s). For primers, defaults to primer vector names or
  \`"barcode"\`; for HMMs, \`"barcode"\`; for ITSx, \`c("ITS1",
  "ITS2")\`.

- min_length, max_length:

  Inclusive bounds on extracted length. Default 1 and infinity; there is
  no fixed amplicon length.

- ...:

  Method options. Primers: \`max_mismatches = 2L\` per primer. HMMs:
  \`seeds\` (required, pretrimmed named sequences or FASTA),
  \`iterations = c(10L,5L,5L,3L,3L)\`, \`coverage =
  c(1,.98,.95,.9,.65)\`, \`evalue = .005\`, \`max_exemplars = 100L\`,
  \`threads = 1L\`, \`tie_tolerance = 1e-6\`, and executable paths
  \`mafft\`, \`hmmbuild\`, \`nhmmer\`. ITSx: \`itsx = "ITSx"\`,
  \`organism = "all"\`, \`threads = 1L\`, \`only_full = TRUE\`,
  \`allow_partial = FALSE\`. Partial regions require an explicit
  \`allow_partial = TRUE\`; \`only_full = FALSE\` alone does not accept
  them. A region must occur in ITSx's emitted marker FASTA and match the
  original sequence at the reported coordinates and orientation. Numeric
  coordinates alone are not evidence that ITSx emitted a valid region.
  Tools must already be installed; nothing is downloaded or installed.

## Value

A list with \`sequences\` (named, forward-oriented extracted DNA),
\`coordinates\` (one row per input/marker, except up to two evidence
rows for ambiguous primer pairs), \`flagged\` (non-extracted coordinate
rows), and \`diagnostics\` (method-specific execution information).
Coordinates are 1-based, inclusive, on the original input, with start
\<= end, and exclude primers for the primer method. Fields include
accession, marker, start, end, strand, forward_mismatches,
reverse_mismatches, support, status, reason, output_id, model_coverage,
evalue, and score. Status is \`"extracted"\` or \`"flagged"\`; success
has an empty reason. Output IDs equal accessions for a single marker;
multi-marker IDs use \`accession\|marker\`. HMM and ITSx results
explicitly have support \`"hmm"\` and \`"itsx"\` and do not establish
PCR primer compatibility. ITSx rows additionally retain completeness and
emitted-FASTA validation fields (including \`itsx_completeness\`,
\`itsx_flanks_complete\`, \`itsx_fasta_present\`, and
\`itsx_fasta_match\`) and reported boundary annotations, so partial,
problematic, absent and mismatched regions can be distinguished from
accepted output.
