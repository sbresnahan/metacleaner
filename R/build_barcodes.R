#' Build a cleaned, taxonomy-aware barcode database
#'
#' An in-memory convenience workflow: optionally download frozen NCBI records,
#' extract barcodes, align taxonomy to original accessions, clean each marker,
#' then dereplicate within each marker and biological lineage. No sequence
#' deduplication is performed before cleaning: cross-taxonomic identical
#' references remain visible to the ambiguity checks.
#'
#' With `reference = NULL`, valid raw input sequences are the reference.
#' Self-support is not independent biological validation. The historical
#' cleaning defaults (`rescue = TRUE`, `exclude_self = FALSE`) are preserved
#' explicitly; use an independently curated reference for validation.
#' Self-exclusion compares ORIGINAL accessions, including for multiple markers.
#'
#' This builder holds raw records, extracted sequences and search results in
#' memory. It is not a streaming or sharded workflow. Large inputs trigger a
#' size warning; use a separately planned sharded workflow for inputs larger
#' than memory. HMM/ITSx extraction still needs the tools documented by
#' [extract_barcodes()]; primer extraction and the native cleaner are R entry
#' points without shell orchestration.
#'
#' @param x Local FASTA path (plain or gzip) or named DNA vector. Empty inputs
#'   are allowed. IDs must be unique, nonempty FASTA tokens; literal pipes are
#'   preserved, not interpreted as accession delimiters.
#' @param term NCBI search term. Supply exactly one of `x` and `term`.
#' @param taxonomy Taxonomy source(s) accepted by [clean_reference()]. Local
#'   tables are first normalized with [normalize_taxonomy()]. Lookups always
#'   use original raw accessions, never generated `accession|marker` IDs.
#' @param forward,reverse Equally sized primer vectors, preferably named with
#'   matching marker labels.
#' @param method Extraction method: `"primers"`, `"hmm"` or `"itsx"`.
#' @param marker Optional marker labels; otherwise inferred by the extractor.
#' @param extraction_args Named list of additional [extract_barcodes()]
#'   arguments, e.g. `list(min_length = 100, max_mismatches = 0)`.
#' @param reference,contaminants FASTA paths or named DNA vectors; alternatively
#'   named lists of these, one entry per marker. `NULL` contaminants skip that
#'   search. Explicit empty reference databases produce no-match decisions.
#' @param identity,coverage,level,require,rescue,exclude_self,engine,threads,max_hits
#'   Cleaning arguments passed explicitly to [clean_reference()].
#' @param dereplicate Run [dereplicate_by_taxonomy()] after cleaning?
#' @param derep_rank,both_strands,containment Taxonomy-aware dereplication
#'   settings. Markers are never merged with each other.
#' @param derep_args Named list of additional dereplication options
#'   (`seed_length`, `verbose`).
#' @param outdir Optional output directory. Files include clean, extracted and
#'   quarantine FASTAs, aligned taxonomy TSV, coordinates, audit and mapping
#'   TSVs. Empty outputs are written as well.
#' @param prefix Output basename, default `"barcodes"`.
#' @param write_extraction_failures Write an additional raw FASTA containing
#'   original inputs failing extraction for at least one marker? This is NOT
#'   the quarantine FASTA: quarantine contains extracted-but-cleaning-flagged
#'   barcodes only. Missing raw sequence values are written as empty entries.
#' @param overwrite Replace builder output files? Default `FALSE`.
#' @param download_file Raw NCBI FASTA destination, required with `term` unless
#'   `outdir` is set. Manifest/batch state remain available for resume.
#' @param download_args Named additional [download_ncbi_sequences()] arguments,
#'   e.g. `list(max_records = 100, resume = TRUE)`. No download is deduplicated.
#' @param verbose Print progress messages.
#' @return A list with `sequences` (also `clean`), `taxonomy`, `extraction`,
#'   marker-wise `cleaning` and `dereplication`, `audit`, `map`, `quarantine`,
#'   `extraction_failures`, `settings` and `files`. Audit and map have exactly
#'   one row per original accession/marker, in extraction order, including
#'   failures. Audit includes the final reason, biological taxonomy, extraction
#'   and cleaning reasons, and final representative. Map includes all originals
#'   with `NA` representative for extraction/cleaning failures; dereplicated
#'   records map directly to their retained representative. Unknown ranks and
#'   taxids remain missing, never synthesized.
#' @export
build_barcode_db <- function(x = NULL, term = NULL, taxonomy,
                             forward = NULL, reverse = NULL,
                             method = c("primers", "hmm", "itsx"), marker = NULL,
                             extraction_args = list(), reference = NULL,
                             contaminants = NULL, identity = 100, coverage = 100,
                             level = "genus", require = NULL, rescue = TRUE,
                             exclude_self = FALSE, engine = c("native", "blast"),
                             threads = 1, max_hits = 100, dereplicate = TRUE,
                             derep_rank = "species", both_strands = TRUE,
                             containment = FALSE, derep_args = list(),
                             outdir = NULL, prefix = "barcodes",
                             write_extraction_failures = FALSE, overwrite = FALSE,
                             download_file = NULL, download_args = list(),
                             verbose = TRUE) {
  if (is.null(x) == is.null(term)) {
    stop("Supply exactly one of `x` or `term`, not both.", call. = FALSE)
  }
  if (missing(taxonomy)) stop("Supply a `taxonomy` source.", call. = FALSE)
  method <- match.arg(method)
  engine <- match.arg(engine)
  level <- normalise_rank(level)
  derep_rank <- normalise_rank(derep_rank, "derep_rank")
  for (nm in c("rescue", "exclude_self", "dereplicate", "both_strands",
               "containment", "write_extraction_failures", "overwrite", "verbose")) {
    check_flag(get(nm), nm)
  }
  check_number(identity, "identity", 0, 100)
  check_number(coverage, "coverage", 0, 100)
  check_number(max_hits, "max_hits", 1)
  check_require(require)
  check_threads(threads)
  extraction_formals <- switch(method, primers = formals(.extract_primers),
                                hmm = formals(.extract_hmm), itsx = formals(.extract_itsx))
  .bb_options(extraction_args, "extraction_args",
              c("x", "forward", "reverse", "method", "marker"),
              setdiff(names(extraction_formals), c("x", "forward", "reverse", "marker")))
  .bb_options(derep_args, "derep_args",
              c("x", "taxonomy", "rank", "both_strands", "containment"),
              c("seed_length", "verbose"))
  .bb_options(download_args, "download_args", c("term", "file", "verbose"),
              setdiff(names(formals(download_ncbi_sequences)),
                      c("term", "file", "verbose")))
  .bb_string(prefix, "prefix")
  if (basename(prefix) != prefix || prefix %in% c(".", "..") ||
      grepl("[/\\\\]", prefix)) {
    stop("`prefix` must be a basename, not a path.", call. = FALSE)
  }
  if (!is.null(outdir)) .bb_string(outdir, "outdir")
  files <- .bb_files(outdir, prefix, write_extraction_failures)
  if (!overwrite && any(file.exists(files))) {
    stop("Builder output files already exist; use `overwrite = TRUE`.",
         call. = FALSE)
  }
  sources <- .bb_sources(taxonomy)
  if (!is.null(term)) {
    .bb_string(term, "term")
    if (is.null(download_file)) {
      if (is.null(outdir)) {
        stop("With `term`, supply `download_file` or `outdir`.", call. = FALSE)
      }
      download_file <- file.path(outdir, paste0(prefix, "_raw.fasta"))
    }
    .bb_string(download_file, "download_file")
    if (download_file %in% unname(files)) {
      stop("`download_file` must differ from builder output files.", call. = FALSE)
    }
    dir.create(dirname(download_file), recursive = TRUE, showWarnings = FALSE)
    downloaded <- do.call(download_ncbi_sequences,
                          c(list(term = term, file = download_file,
                                 verbose = verbose), download_args))
    if (inherits(downloaded, "ncbi_retrieval_progress")) {
      stop("NCBI retrieval paused at a validated checkpoint. Resume the ",
           "download with the same paths and resume = TRUE before building; ",
           "no barcode extraction or cleaning has been performed.",
           call. = FALSE)
    }
    x <- download_file
  }
  # Conservative warning, not an estimate that the whole workflow will fit.
  disk_bytes <- if (is.character(x) && length(x) == 1L && is.null(names(x)) &&
                    !is.na(x) && file.exists(x)) {
    file.info(x)$size
  } else 0
  large_message <- paste0(
    "This convenience builder is in-memory, not streaming. Plan a ",
    "separate sharded workflow for inputs larger than memory.")
  if (disk_bytes > 512 * 1024^2) warning(large_message, call. = FALSE)
  raw <- .bb_input(x, "x")
  if (disk_bytes <= 512 * 1024^2 &&
      (as.numeric(utils::object.size(raw)) > 512 * 1024^2 || length(raw) > 100000L)) {
    warning(large_message, call. = FALSE)
  }
  extraction <- if (length(raw)) {
    do.call(extract_barcodes,
            c(list(x = raw, forward = forward, reverse = reverse,
                   method = method, marker = marker), extraction_args))
  } else {
    .bb_empty_extraction(forward, reverse, method, marker, extraction_args)
  }
  coords <- extraction$coordinates
  # Ambiguous primer extraction may retain two coordinate evidence rows for a
  # single accession/marker. Keep that evidence in extraction$coordinates, but
  # never count the same biological record twice in the audit or mapping.
  coords <- coords[!duplicated(coords[, c("accession", "marker"), drop = FALSE]),
                   , drop = FALSE]
  markers <- unique(coords$marker)
  if (!length(markers)) markers <- extraction$diagnostics$markers
  .extract_markers(markers)
  if (any(grepl("[[:space:]]", markers))) {
    stop("Marker labels must be FASTA tokens.", call. = FALSE)
  }
  default_ref <- raw[!is.na(raw) & nzchar(raw) &
                       grepl("^[ACGTURYSWKMBDHVN]+$", toupper(raw))]
  refs <- .bb_databases(reference, markers, default_ref, "reference")
  cons <- .bb_databases(contaminants, markers, NULL, "contaminants")
  needed <- unique(c(names(raw), unlist(lapply(refs, names), use.names = FALSE),
                      unlist(lapply(cons, names), use.names = FALSE)))
  tax <- .bb_taxonomy(needed, sources, verbose)
  audit <- data.frame(
    accession = coords$accession, marker = coords$marker,
    output_id = coords$output_id, extraction_status = coords$status,
    extraction_reason = coords$reason, cleaning_reason = rep(NA_character_, nrow(coords)),
    stage = rep("extraction", nrow(coords)), reason = coords$reason,
    representative = rep(NA_character_, nrow(coords)),
    stringsAsFactors = FALSE)
  audit <- cbind(audit, tax[match(audit$accession, tax$id),
                            c("taxid", taxonomic_ranks()), drop = FALSE])
  rownames(audit) <- NULL
  cleaning <- dereplication <- stats::setNames(vector("list", length(markers)), markers)
  clean <- quarantine <- stats::setNames(character(), character())
  mapping <- data.frame(
    accession = coords$accession, marker = coords$marker, output_id = coords$output_id,
    representative = rep(NA_character_, nrow(coords)),
    reason = coords$reason, strand = rep(NA_character_, nrow(coords)),
    stringsAsFactors = FALSE)
  for (m in markers) {
    rows <- which(coords$marker == m & coords$status == "extracted")
    ids <- coords$output_id[rows]
    q <- extraction$sequences[ids]
    # Each marker has at most one product per raw accession. Cleaning with raw
    # IDs avoids query/reference namespace collisions and makes exclude_self
    # meaningful. Only QUERY fields are then renamed using this explicit map;
    # subjects remain reference accessions. Never parse an output ID at '|'.
    names(q) <- coords$accession[rows]
    cl <- .bb_clean(q, refs[[m]], cons[[m]], tax, identity, coverage, level,
                    require, rescue, exclude_self, engine, threads, max_hits, verbose)
    cl <- .bb_remap_queries(cl, names(q), ids)
    cleaning[[m]] <- cl
    st <- cl$status[match(ids, cl$status$id), , drop = FALSE]
    audit$cleaning_reason[rows] <- ifelse(st$flagged, st$reason, "kept")
    audit$reason[rows] <- ifelse(st$flagged, st$reason, "kept")
    audit$stage[rows] <- ifelse(st$flagged, "cleaning", "retained")
    quarantine <- c(quarantine, extraction$sequences[ids[st$flagged]])
    kept <- cl$clean
    # The source tax table, rather than cleaner hit lineages, preserves taxid
    # and missing ranks even for records never needing a taxonomy lookup.
    kt <- tax[match(coords$accession[match(names(kept), coords$output_id)], tax$id),
              , drop = FALSE]
    kt$id <- as.character(names(kept))
    rownames(kt) <- NULL
    if (dereplicate) {
      dr <- do.call(dereplicate_by_taxonomy,
                    c(list(x = kept, taxonomy = kt, rank = derep_rank,
                           both_strands = both_strands, containment = containment),
                      derep_args))
    } else {
      dr <- list(sequences = kept, taxonomy = kt,
                 map = data.frame(id = names(kept), representative = names(kept),
                                  reason = rep("representative", length(kept)),
                                  strand = rep("+", length(kept)),
                                  stringsAsFactors = FALSE))
    }
    dereplication[[m]] <- dr
    clean <- c(clean, dr$sequences)
    drows <- match(dr$map$id, audit$output_id)
    audit$representative[drows] <- dr$map$representative
    removed <- dr$map$reason != "representative"
    audit$stage[drows[removed]] <- "dereplication"
    audit$reason[drows[removed]] <- dr$map$reason[removed]
    mapping$representative[drows] <- dr$map$representative
    mapping$strand[drows] <- dr$map$strand
  }
  if (!length(clean)) clean <- stats::setNames(character(), character())
  if (!length(quarantine)) quarantine <- stats::setNames(character(), character())
  mapping$reason <- audit$reason
  mapping$stage <- audit$stage
  tx <- tax[match(coords$accession[match(names(clean), coords$output_id)], tax$id),
            , drop = FALSE]
  tx$id <- as.character(names(clean))
  rownames(tx) <- NULL
  fail_ids <- unique(coords$accession[coords$status != "extracted"])
  failures <- raw[fail_ids]
  result <- list(
    sequences = clean, clean = clean, taxonomy = tx, extraction = extraction,
    cleaning = cleaning, dereplication = dereplication, audit = audit, map = mapping,
    quarantine = quarantine, extraction_failures = failures,
    settings = list(method = method, marker = markers, extraction_args = extraction_args,
                    identity = identity, coverage = coverage, level = level,
                    require = require, rescue = rescue, exclude_self = exclude_self,
                    engine = engine, threads = threads, max_hits = max_hits,
                    reference_is_raw_input = is.null(reference),
                    independent_validation = FALSE,
                    dereplicate = dereplicate, derep_rank = derep_rank,
                    both_strands = both_strands, containment = containment,
                    derep_args = derep_args, n_input = length(raw),
                    excluded_default_reference = setdiff(names(raw), names(default_ref)),
                    download_file = download_file, prefix = prefix),
    files = files)
  if (length(files)) .bb_write(result, outdir)
  msg(verbose, "Built ", length(clean), " barcode representative(s); ",
      length(quarantine), " extracted barcode(s) quarantined; ",
      nrow(audit), " accession/marker audit record(s).")
  result
}

.bb_string <- function(x, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x) ||
      !nzchar(trimws(x)) || grepl("[\r\n\t]", x)) {
    stop("`", name, "` must be one nonempty string.", call. = FALSE)
  }
}

.bb_options <- function(x, name, reserved, allowed = NULL) {
  if (!is.list(x) || (length(x) &&
      (is.null(names(x)) || anyNA(names(x)) || any(!nzchar(names(x))) ||
       anyDuplicated(names(x)) || any(names(x) %in% reserved) ||
       (!is.null(allowed) && any(!names(x) %in% allowed))))) {
    stop("`", name, "` must be a uniquely named list of additional options; ",
         "do not override explicit builder arguments.", call. = FALSE)
  }
}

.bb_input <- function(x, arg, valid = FALSE) {
  if (is.character(x) && length(x) == 1L && is.null(names(x))) {
    if (is.na(x) || !file.exists(x)) {
      stop("FASTA file for `", arg, "` does not exist.", call. = FALSE)
    }
    con <- if (grepl("\\.gz$", x, ignore.case = TRUE)) gzfile(x, "rt") else file(x, "rt")
    on.exit(close(con), add = TRUE)
    # Probe for a meaningful line without holding a second full copy of FASTA.
    repeat {
      lines <- readLines(con, n = 1000L, warn = FALSE)
      if (!length(lines)) return(stats::setNames(character(), character()))
      if (any(nzchar(trimws(lines)) & !grepl("^\\s*;", lines))) break
    }
    x <- .extract_read_fasta(x)
  }
  if (!is.character(x) || (length(x) && is.null(names(x))) ||
      anyNA(names(x)) || any(!nzchar(names(x))) ||
      any(grepl("[[:space:]]", names(x))) || anyDuplicated(names(x))) {
    stop("`", arg, "` needs unique nonempty FASTA-token IDs.", call. = FALSE)
  }
  if (!length(x)) x <- stats::setNames(character(), character())
  if (valid && any(is.na(x) | !nzchar(x) |
                   !grepl("^[ACGTURYSWKMBDHVN]+$", toupper(x)))) {
    stop("`", arg, "` must contain nonempty IUPAC DNA sequences.", call. = FALSE)
  }
  x
}

.bb_sources <- function(taxonomy) {
  if (is.data.frame(taxonomy)) return(list(normalize_taxonomy(taxonomy)))
  if (is.character(taxonomy)) taxonomy <- as.list(taxonomy)
  if (!is.list(taxonomy) || !length(taxonomy)) {
    stop("Supply at least one taxonomy source.", call. = FALSE)
  }
  lapply(taxonomy, function(s) {
    if (is.data.frame(s)) return(normalize_taxonomy(s))
    .bb_string(s, "taxonomy source")
    if (tolower(s) == "ncbi") return("ncbi")
    if (grepl("\\.(sql|sqlite|sqlite3|db)$", s, ignore.case = TRUE)) {
      return(resolve_taxonomy_sources(s)[[1L]])
    }
    normalize_taxonomy(s)
  })
}

.bb_taxonomy <- function(ids, sources, verbose) {
  out <- normalize_taxonomy(empty_lineages(), ids = ids)
  todo <- seq_along(ids)
  for (s in sources) {
    if (!length(todo)) break
    got <- if (is.data.frame(s)) normalize_taxonomy(s, ids = ids[todo]) else {
      normalize_taxonomy(get_lineages(ids[todo], list(s), verbose = verbose),
                         ids = ids[todo])
    }
    known <- rowSums(!is.na(got[, -1L, drop = FALSE])) > 0
    out[todo[known], ] <- got[known, , drop = FALSE]
    todo <- todo[!known]
  }
  out
}

.bb_empty_extraction <- function(forward, reverse, method, marker, args) {
  lo <- if (is.null(args$min_length)) 1L else args$min_length
  hi <- if (is.null(args$max_length)) Inf else args$max_length
  .extract_number(lo, "min_length", 1, integer = TRUE)
  .extract_number(hi, "max_length", lo, finite = FALSE, integer = TRUE)
  if (method == "primers") {
    valid <- function(p) {
      is.character(p) && length(p) && !anyNA(p) &&
        all(nchar(p) >= 3L & grepl("^[ACGTRYSWKMBDHVN]+$", toupper(p)))
    }
    if (!valid(forward) || !valid(reverse) || length(forward) != length(reverse)) {
      stop("Supply equally sized forward/reverse DNA primers (at least 3 bases).",
           call. = FALSE)
    }
    if (!is.null(names(forward)) && !is.null(names(reverse)) &&
        !identical(names(forward), names(reverse))) {
      stop("Named forward/reverse primers must have identical marker order.",
           call. = FALSE)
    }
    mm <- if (is.null(args$max_mismatches)) 2L else args$max_mismatches
    .extract_number(mm, "max_mismatches", 0, integer = TRUE)
  } else if (!is.null(forward) || !is.null(reverse)) {
    stop("Profile extraction does not verify PCR primer compatibility.", call. = FALSE)
  }
  if (is.null(marker)) {
    marker <- if (method == "itsx") c("ITS1", "ITS2") else if (method == "hmm") {
      "barcode"
    } else if (!is.null(names(forward))) names(forward) else if (!is.null(names(reverse))) {
      names(reverse)
    } else if (length(forward) > 1L) paste0("marker", seq_along(forward)) else "barcode"
  }
  .extract_markers(marker)
  if (any(grepl("[[:space:]]", marker))) {
    stop("Marker labels must be FASTA tokens.", call. = FALSE)
  }
  if (method == "primers" && length(marker) != length(forward)) {
    stop("Provide one marker label per primer pair.", call. = FALSE)
  }
  if (method == "hmm" && length(marker) != 1L) {
    stop("HMM extraction needs one marker.", call. = FALSE)
  }
  co <- .extract_row("", marker[1L], method)[FALSE, , drop = FALSE]
  list(sequences = stats::setNames(character(), character()), coordinates = co,
       flagged = co, diagnostics = list(markers = marker))
}

.bb_databases <- function(x, markers, default, arg) {
  if (is.list(x)) {
    if (is.null(names(x)) || anyNA(names(x)) || anyDuplicated(names(x)) ||
        !setequal(names(x), markers)) {
      stop("Marker-wise `", arg, "` must have one named entry per marker.",
           call. = FALSE)
    }
    out <- x[markers]
  } else out <- stats::setNames(rep(list(if (is.null(x)) default else x), length(markers)), markers)
  lapply(out, function(z) if (is.null(z)) NULL else .bb_input(z, arg, valid = TRUE))
}

.bb_clean <- function(q, ref, con, tax, identity, coverage, level, require,
                      rescue, exclude_self, engine, threads, max_hits, verbose) {
  if (!length(con)) con <- NULL
  if (length(q) && length(ref)) {
    return(clean_reference(q, ref, con, taxonomy = tax, identity = identity,
                           coverage = coverage, level = level, require = require,
                           rescue = rescue, exclude_self = exclude_self,
                           engine = engine, threads = threads, max_hits = max_hits,
                           verbose = verbose))
  }
  ch <- if (length(q) && length(con)) {
    search_sequences(q, con, identity = identity, coverage = coverage, max_hits = 1,
                     best_hit = FALSE, engine = engine, threads = threads, verbose = verbose)
  } else NULL
  # classify_queries in older releases cannot construct zero-row status.
  st <- if (length(q)) {
    classify_queries(names(q), empty_hits(), ch, taxonomy = tax, level = level,
                     require = require, rescue = rescue, verbose = verbose)$status
  } else {
    data.frame(id = character(), flagged = logical(), reason = character(),
               database = character(), top_hit = character(), identity = double(),
               coverage = double(), n_hits = integer(), hit_taxa = character(),
               stringsAsFactors = FALSE)
  }
  keep <- st$id[!st$flagged]
  list(clean = q[keep], taxonomy = normalize_taxonomy(tax, ids = keep), status = st,
       flagged = st[st$flagged, , drop = FALSE],
       hits = list(reference = empty_hits(), contaminants = ch),
       settings = list(rescue = rescue, exclude_self = exclude_self))
}

.bb_remap_queries <- function(cl, original, output) {
  rename <- function(ids) output[match(ids, original)]
  names(cl$clean) <- rename(names(cl$clean))
  cl$status$id <- rename(cl$status$id)
  cl$flagged$id <- rename(cl$flagged$id)
  cl$taxonomy$id <- rename(cl$taxonomy$id)
  for (db in names(cl$hits)) {
    if (!is.null(cl$hits[[db]])) cl$hits[[db]]$query <- rename(cl$hits[[db]]$query)
  }
  cl
}

.bb_files <- function(outdir, prefix, raw_failures) {
  if (is.null(outdir)) return(stats::setNames(character(), character()))
  suffix <- c(fasta = "_clean.fasta", taxonomy = "_taxonomy.tsv",
              extracted = "_extracted.fasta", quarantine = "_quarantine.fasta",
              audit = "_audit.tsv", map = "_map.tsv", coordinates = "_coordinates.tsv")
  if (raw_failures) suffix <- c(suffix, extraction_failures = "_extraction_failed_raw.fasta")
  stats::setNames(file.path(outdir, paste0(prefix, suffix)), names(suffix))
}

.bb_write <- function(result, outdir) {
  if (!dir.exists(outdir) && !dir.create(outdir, recursive = TRUE)) {
    stop("Could not create output directory.", call. = FALSE)
  }
  f <- result$files
  write_fasta(result$sequences, f[["fasta"]])
  write_fasta(result$extraction$sequences, f[["extracted"]])
  write_fasta(result$quarantine, f[["quarantine"]])
  for (nm in c("taxonomy", "audit", "map", "coordinates")) {
    value <- if (nm == "coordinates") result$extraction$coordinates else result[[nm]]
    utils::write.table(value, f[[nm]], sep = "\t", row.names = FALSE,
                       quote = TRUE, na = "NA")
  }
  if ("extraction_failures" %in% names(f)) {
    raw <- result$extraction_failures
    raw[is.na(raw)] <- ""
    write_fasta(raw, f[["extraction_failures"]])
  }
  invisible(f)
}
