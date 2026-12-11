# Dereplicate sequences without discarding taxonomic ambiguity

Exact matches use indexed canonical sequence keys, not all-pairs
searches. Comparisons ignore letter case and treat U as T; IUPAC
ambiguity symbols match literally. Reverse complements count as exact
matches when requested. Returned sequences retain their original
spelling and orientation.

## Usage

``` r
dereplicate_by_taxonomy(
  x,
  taxonomy,
  rank = "species",
  both_strands = TRUE,
  containment = FALSE,
  ...
)
```

## Arguments

- x:

  A named character vector of DNA sequences or a FASTA path. Empty
  vectors/files are allowed. Duplicate/empty IDs and empty/invalid
  individual sequences are rejected rather than silently losing
  accession provenance.

- taxonomy:

  A local taxonomy file or lineage table; see \[normalize_taxonomy()\].

- rank:

  Resolution requirement, default \`"species"\`.

- both_strands:

  Whether reverse complements can merge.

- containment:

  Whether a shorter exact substring can merge into a longer sequence
  within the same resolved lineage.

- ...:

  Optional \`seed_length\` (positive integer, default 12) and
  \`verbose\` (logical, default FALSE). Other arguments are rejected.

## Value

A list with \`sequences\`, the retained original sequences;
\`taxonomy\`, their aligned biological lineage table; \`map\`, one row
per original accession, in input order; \`summary\`, counts and search
diagnostics; and \`ambiguous_groups\`, shared exact sequence groups
spanning multiple taxonomic partitions (including unresolved records).

Map columns include \`id\`, final \`representative\`,
\`exact_representative\`, \`reason\` (\`representative\`, \`exact\`, or
\`containment\`), \`strand\` (the orientation of the original relative
to its final representative), \`resolved\`, \`lineage_group\`,
\`sequence_group\`, and \`ambiguous_group\`. Ambiguity is a
shared-sequence warning, not proof of taxonomic conflict.
Sequence/lineage group numbers are deterministic for the same input set;
ambiguity is measured before containment and is never erased by it.

## Details

Two records can merge only if their normalized taxid AND all seven rank
fields agree. A positive NCBI taxid, or a resolved genus/species lineage
including \`rank\`, is required. Records without either remain separate
even if their sequences and missing taxonomy fields agree. \`rank\` is a
resolution requirement, never permission to combine distinct species at
a broader rank. This deliberately conservative policy also keeps
differing taxids separate when their names agree, and
incomplete/conflicting lineages separate.

Exact representatives are the lexicographically smallest accessions
(radix ordering). Optional containment processes longest sequences
first, breaking ties by accession. A within-lineage k-mer index
restricts literal substring checks to seeded retained sequences. Only
retained sequences are indexed, so maps always point directly to final
representatives, including containment chains. Short sequences use
correspondingly shorter seeds, without losing matches. No cross-taxonomy
containment search or online lookup is performed.
