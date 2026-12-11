# Normalize a local biological taxonomy table

Converts a lineage table or a file accepted by \[read_taxonomy()\] to
the standard \`id\`, \`taxid\`, and seven-rank table. Missing ranks
remain \`NA\`: this function never invents biological names, propagates
parent names into missing ranks, or creates exporter placeholder taxa.

## Usage

``` r
normalize_taxonomy(taxonomy, ids = NULL)
```

## Arguments

- taxonomy:

  A data frame or a local taxonomy file. Table column names are
  case-insensitive; accession/seqid and kingdom/superkingdom aliases are
  accepted. No online taxonomy lookups are performed.

- ids:

  Optional accession vector. If supplied, return one row per requested
  accession in that order, including all-\`NA\` taxonomy for missing
  accessions. Version-free matching is used only when the base accession
  has an unambiguous taxonomy.

## Value

A standard lineage data frame.
