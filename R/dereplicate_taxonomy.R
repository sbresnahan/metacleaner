#' Normalize a local biological taxonomy table
#'
#' Converts a lineage table or a file accepted by [read_taxonomy()] to the
#' standard `id`, `taxid`, and seven-rank table. Missing ranks remain `NA`:
#' this function never invents biological names, propagates parent names into
#' missing ranks, or creates exporter placeholder taxa.
#'
#' @param taxonomy A data frame or a local taxonomy file. Table column names
#'   are case-insensitive; accession/seqid and kingdom/superkingdom aliases
#'   are accepted. No online taxonomy lookups are performed.
#' @param ids Optional accession vector. If supplied, return one row per
#'   requested accession in that order, including all-`NA` taxonomy for missing
#'   accessions. Version-free matching is used only when the base accession
#'   has an unambiguous taxonomy.
#' @return A standard lineage data frame.
#' @export
normalize_taxonomy <- function(taxonomy, ids = NULL) {
  if (is.character(taxonomy) && length(taxonomy) == 1L &&
      !is.na(taxonomy)) {
    taxonomy <- read_taxonomy(taxonomy)
  }
  if (!is.data.frame(taxonomy)) {
    stop("`taxonomy` must be a lineage data frame or a local taxonomy file.",
         call. = FALSE)
  }
  nm <- tolower(trimws(names(taxonomy)))
  id_col <- match(TRUE, nm %in% c("id", "accession", "seqid", "qseqid",
                                 "sequence_id"))
  if (is.na(id_col)) {
    stop("`taxonomy` must have an ID/accession column.", call. = FALSE)
  }
  clean <- function(v) {
    v <- trimws(as.character(v))
    missing <- tolower(v) %in% c("", "na", "n/a", "null", "none", "unknown",
                                 "unclassified", "unidentified", "unassigned",
                                 "not assigned")
    v[missing] <- NA_character_
    v
  }
  ranks <- list()
  for (r in taxonomic_ranks()) {
    aliases <- if (r == "domain") c("domain", "superkingdom", "kingdom", "realm") else r
    j <- match(aliases, nm)
    j <- j[!is.na(j)]
    if (length(j)) {
      v <- clean(taxonomy[[j[1L]]])
      v <- sub("^[dkpcofgs]__", "", v)
      ranks[[r]] <- clean(v)
    }
  }
  tj <- match(TRUE, nm %in% c("taxid", "taxonomy_id", "tax_id"))
  tid <- if (is.na(tj)) rep(NA_character_, nrow(taxonomy)) else clean(taxonomy[[tj]])
  tid[tid %in% c("0", "-1")] <- NA_character_
  out <- make_lineages(trimws(as.character(taxonomy[[id_col]])), tid, ranks)
  if (anyNA(out$id) || any(!nzchar(out$id))) {
    stop("Taxonomy IDs must be non-missing and non-empty.", call. = FALSE)
  }
  # Duplicate IDs may repeat identical information, but may not silently pick
  # one of two conflicting biological assignments.
  key <- .dt_lineage_keys(out)
  first <- match(out$id, out$id)
  if (any(key != key[first])) {
    stop("Conflicting taxonomy rows for the same accession.", call. = FALSE)
  }
  out <- out[!duplicated(out$id), , drop = FALSE]
  key <- key[!duplicated(first)]
  if (!is.null(ids)) {
    if (!is.character(ids) || anyNA(ids) || any(!nzchar(ids))) {
      stop("`ids` must be a character vector of non-empty accessions.", call. = FALSE)
    }
    m <- match(ids, out$id)
    missing <- which(is.na(m))
    if (length(missing) && nrow(out)) {
      base <- base_accession(out$id)
      base_first <- match(base, base)
      conflict <- unique(base[key != key[base_first]])
      fallback <- match(base_accession(ids[missing]), base)
      fallback[base_accession(ids[missing]) %in% conflict] <- NA_integer_
      m[missing] <- fallback
    }
    out <- out[m, , drop = FALSE]
    out$id <- ids
  }
  rownames(out) <- NULL
  out
}

# Length-prefixed fields distinguish missing values from literal names, and
# avoid collisions from delimiters embedded in biological names.
.dt_lineage_keys <- function(taxonomy) {
  fields <- lapply(taxonomy[, c("taxid", taxonomic_ranks()), drop = FALSE],
                   function(v) ifelse(is.na(v), "N;", paste0("V", nchar(v), ":", v, ";")))
  do.call(paste0, fields)
}

.dt_resolved <- function(taxonomy, rank) {
  # Non-numeric/local/synthetic taxids are not sufficient evidence of a
  # resolved NCBI biological taxon. They still participate in partition keys.
  has_taxid <- !is.na(taxonomy$taxid) & grepl("^[1-9][0-9]*$", taxonomy$taxid)
  uncertain <- function(v) {
    is.na(v) | grepl(
      "(^|[[:space:]_])(sp|spp|cf|aff)\\.?($|[[:space:]_])|(^|[[:space:]_])(unknown|unclassified|unidentified|uncultured)($|[[:space:]_])",
      v, ignore.case = TRUE)
  }
  has_lineage <- !uncertain(taxonomy$species) & !uncertain(taxonomy$genus) &
    !uncertain(taxonomy[[rank]])
  has_taxid | has_lineage
}

#' Dereplicate sequences without discarding taxonomic ambiguity
#'
#' Exact matches use indexed canonical sequence keys, not all-pairs searches.
#' Comparisons ignore letter case and treat U as T; IUPAC ambiguity symbols
#' match literally. Reverse complements count as exact matches when requested.
#' Returned sequences retain their original spelling and orientation.
#'
#' Two records can merge only if their normalized taxid AND all seven rank
#' fields agree. A positive NCBI taxid, or a resolved genus/species lineage
#' including `rank`, is required. Records without either remain separate even
#' if their sequences and missing taxonomy fields agree. `rank` is a resolution
#' requirement, never permission to combine distinct species at a broader rank.
#' This deliberately conservative policy also keeps differing taxids separate
#' when their names agree, and incomplete/conflicting lineages separate.
#'
#' Exact representatives are the lexicographically smallest accessions (radix
#' ordering). Optional containment processes longest sequences first, breaking
#' ties by accession. A within-lineage k-mer index restricts literal substring
#' checks to seeded retained sequences. Only retained sequences are indexed, so
#' maps always point directly to final representatives, including containment
#' chains. Short sequences use correspondingly shorter seeds, without losing
#' matches. No cross-taxonomy containment search or online lookup is performed.
#'
#' @param x A named character vector of DNA sequences or a FASTA path. Empty
#'   vectors/files are allowed. Duplicate/empty IDs and empty/invalid individual
#'   sequences are rejected rather than silently losing accession provenance.
#' @param taxonomy A local taxonomy file or lineage table; see
#'   [normalize_taxonomy()].
#' @param rank Resolution requirement, default `"species"`.
#' @param both_strands Whether reverse complements can merge.
#' @param containment Whether a shorter exact substring can merge into a
#'   longer sequence within the same resolved lineage.
#' @param ... Optional `seed_length` (positive integer, default 12) and
#'   `verbose` (logical, default FALSE). Other arguments are rejected.
#' @return A list with `sequences`, the retained original sequences; `taxonomy`,
#'   their aligned biological lineage table; `map`, one row per original
#'   accession, in input order; `summary`, counts and search diagnostics; and
#'   `ambiguous_groups`, shared exact sequence groups spanning multiple
#'   taxonomic partitions (including unresolved records).
#'
#'   Map columns include `id`, final `representative`, `exact_representative`,
#'   `reason` (`representative`, `exact`, or `containment`), `strand` (the
#'   orientation of the original relative to its final representative),
#'   `resolved`, `lineage_group`, `sequence_group`, and `ambiguous_group`.
#'   Ambiguity is a shared-sequence warning, not proof of taxonomic conflict.
#'   Sequence/lineage group numbers are deterministic for the same input set;
#'   ambiguity is measured before containment and is never erased by it.
#' @export
dereplicate_by_taxonomy <- function(x, taxonomy, rank = "species",
                                    both_strands = TRUE, containment = FALSE, ...) {
  rank <- normalise_rank(rank, "rank")
  check_flag(both_strands, "both_strands")
  check_flag(containment, "containment")
  dots <- list(...)
  if (length(dots) && (is.null(names(dots)) || any(!nzchar(names(dots))) ||
                       anyDuplicated(names(dots)) ||
                       any(!names(dots) %in% c("seed_length", "verbose")))) {
    stop("`...` accepts only named `seed_length` and `verbose` arguments.",
         call. = FALSE)
  }
  seed_length <- if (is.null(dots$seed_length)) 12L else dots$seed_length
  check_number(seed_length, "seed_length", 1, .Machine$integer.max)
  if (seed_length != floor(seed_length)) {
    stop("`seed_length` must be an integer.", call. = FALSE)
  }
  verbose <- if (is.null(dots$verbose)) FALSE else dots$verbose
  check_flag(verbose, "verbose")
  if (is.character(x) && length(x) == 1L && is.null(names(x)) && !is.na(x)) {
    if (!file.exists(x)) stop("FASTA file not found: ", x, call. = FALSE)
    # Unlike read_fasta(), do not silently discard empty records: every
    # accession must either be mapped or cause a validation error.
    parsed <- parse_fasta_raw(read_raw(x))
    x <- stats::setNames(parsed$sequence, extract_accession(parsed$header))
  }
  if (is.null(x)) x <- character(0)
  if (!is.character(x) || (length(x) && is.null(names(x)))) {
    stop("`x` must be a named character vector or a FASTA path.", call. = FALSE)
  }
  ids <- names(x)
  if (!length(x)) {
    x <- stats::setNames(character(0), character(0))
    ids <- character(0)
  }
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("Sequence IDs must be unique, non-missing and non-empty.", call. = FALSE)
  }
  if (anyNA(x) || any(!nzchar(x)) ||
      any(!grepl("^[ACGTURYSWKMBDHVNacgturyswkmbdhvn]+$", x))) {
    stop("Sequences must be non-empty, non-missing IUPAC DNA strings.", call. = FALSE)
  }
  tax <- normalize_taxonomy(taxonomy, ids = ids)
  resolved <- .dt_resolved(tax, rank)
  lineage_key <- .dt_lineage_keys(tax)
  # Each unresolved accession is its own partition, never a shared NA group.
  lineage_key <- ifelse(resolved, paste0("R", lineage_key),
                        paste0("U", nchar(ids), ":", ids))
  lineage_group <- match(lineage_key, sort(unique(lineage_key), method = "radix"))
  norm <- chartr("U", "T", toupper(unname(x)))
  rc <- if (both_strands && length(x)) revcomp_cpp(norm) else norm
  canonical <- if (both_strands) pmin(norm, rc) else norm
  sequence_group <- match(canonical, sort(unique(canonical), method = "radix"))
  # Integer component keys cannot collide, irrespective of sequence alphabet.
  exact_key <- paste(lineage_group, sequence_group, sep = ":")
  accession_order <- order(ids, method = "radix")
  exact <- accession_order[!duplicated(exact_key[accession_order])]
  exact_rep <- exact[match(exact_key, exact_key[exact])]
  final <- seq_along(x)
  comparisons <- 0
  if (containment && length(exact)) {
    groups <- split(exact, lineage_group[exact])
    for (g in groups) {
      if (length(g) < 2L || length(unique(nchar(norm[g]))) < 2L) next
      g <- g[order(-nchar(norm[g]), ids[g], method = "radix")]
      k <- as.integer(min(seed_length, min(nchar(norm[g]))))
      index <- new.env(hash = TRUE, parent = emptyenv())
      for (j in seq_along(g)) {
        i <- g[j]
        seeds <- substr(norm[i], 1L, k)
        if (both_strands) seeds <- unique(c(seeds, substr(rc[i], 1L, k)))
        candidates <- sort(unique(unlist(lapply(seeds, function(s) {
          get0(s, envir = index, inherits = FALSE, ifnotfound = integer(0))
        }), use.names = FALSE)))
        found <- FALSE
        for (candidate in candidates) {
          target <- g[candidate]
          if (nchar(norm[target]) <= nchar(norm[i])) next
          comparisons <- comparisons + 1
          if (grepl(norm[i], norm[target], fixed = TRUE) ||
              (both_strands && grepl(rc[i], norm[target], fixed = TRUE))) {
            final[i] <- target
            found <- TRUE
            break
          }
        }
        if (!found) {
          starts <- seq_len(nchar(norm[i]) - k + 1L)
          words <- unique(substring(norm[i], starts, starts + k - 1L))
          for (word in words) {
            old <- get0(word, envir = index, inherits = FALSE, ifnotfound = integer(0))
            assign(word, c(old, j), envir = index)
          }
        }
      }
    }
  }
  final <- final[exact_rep]
  keep <- sort(unique(final))
  reason <- rep("representative", length(x))
  reason[seq_along(x) != final] <- "exact"
  reason[nchar(norm) < nchar(norm[final])] <- "containment"
  # Direct orientation, rather than orientation along intermediate edges.
  strand <- rep("+", length(x))
  if (both_strands) {
    for (i in which(seq_along(x) != final)) {
      if (!grepl(norm[i], norm[final[i]], fixed = TRUE)) strand[i] <- "-"
    }
  }
  seq_groups <- split(seq_along(x), sequence_group)
  ambiguous <- vapply(seq_groups, function(g) length(unique(lineage_group[g])) > 1L,
                      logical(1))
  shared <- seq_groups[ambiguous]
  ambiguous_ids <- as.integer(names(shared))
  ambiguous_group <- rep(NA_integer_, length(x))
  is_shared <- sequence_group %in% ambiguous_ids
  ambiguous_group[is_shared] <- sequence_group[is_shared]
  map <- data.frame(id = ids, representative = ids[final],
                    exact_representative = ids[exact_rep], reason = reason,
                    strand = strand, taxid = tax$taxid, resolved = resolved,
                    lineage_group = lineage_group, sequence_group = sequence_group,
                    ambiguous_group = ambiguous_group,
                    stringsAsFactors = FALSE)
  ambiguity <- data.frame(
    sequence_group = ambiguous_ids,
    n_records = vapply(shared, length, integer(1)),
    n_lineages = vapply(shared, function(g) length(unique(lineage_group[g])), integer(1)),
    n_representatives = vapply(shared, function(g) length(unique(final[g])), integer(1)),
    stringsAsFactors = FALSE, row.names = NULL)
  ambiguity$ids <- I(lapply(shared, function(g) sort(ids[g], method = "radix")))
  summary <- list(
    input = length(x), retained = length(keep), removed = length(x) - length(keep),
    exact_removed = sum(reason == "exact"), containment_removed = sum(reason == "containment"),
    unresolved = sum(!resolved), ambiguous_groups = nrow(ambiguity),
    ambiguous_records = sum(!is.na(ambiguous_group)), rank = rank,
    both_strands = both_strands, containment = containment,
    containment_comparisons = comparisons)
  msg(verbose, "Retained ", length(keep), " of ", length(x), " sequences; ",
      nrow(ambiguity), " shared-sequence ambiguity group(s).")
  kept_taxonomy <- tax[keep, , drop = FALSE]
  rownames(kept_taxonomy) <- NULL
  list(sequences = x[keep], taxonomy = kept_taxonomy,
       map = map, summary = summary, ambiguous_groups = ambiguity)
}
