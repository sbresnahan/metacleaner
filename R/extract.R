#' Extract barcode regions with primers or optional profile tools
#'
#' Primers are supplied in their synthesized 5'-to-3' orientation, including
#' the reverse primer. Both strands are searched without indels. Degenerate
#' primer bases match the corresponding unambiguous reference bases; ambiguous
#' reference bases (including N) always count as substitutions. The last three
#' bases at each primer's 3' end must match. Primers are removed from output.
#' Multiple possible primer pairs are quarantined, not resolved by length or
#' mismatch count. At most two candidate rows are retained as ambiguity evidence.
#'
#' @param x Named character vector of DNA sequences, or a FASTA filename.
#' @param forward,reverse Primer sequences, or equally sized named vectors of
#'   primer sequences (one pair per marker). User-supplied primers are used
#'   verbatim, with no organism-specific or PCR-stage-specific replacement.
#' @param method Extraction method: primers, iterative nucleotide HMMs, or ITSx.
#' @param marker Marker label(s). For primers, defaults to primer vector names
#'   or `"barcode"`; for HMMs, `"barcode"`; for ITSx, `c("ITS1", "ITS2")`.
#' @param min_length,max_length Inclusive bounds on extracted length. Default
#'   1 and infinity; there is no fixed amplicon length.
#' @param ... Method options. Primers: `max_mismatches = 2L` per primer.
#'   HMMs: `seeds` (required, pretrimmed named sequences or FASTA),
#'   `iterations = c(10L,5L,5L,3L,3L)`,
#'   `coverage = c(1,.98,.95,.9,.65)`, `evalue = .005`,
#'   `max_exemplars = 100L`, `threads = 1L`, `tie_tolerance = 1e-6`,
#'   and executable paths `mafft`, `hmmbuild`, `nhmmer`.
#'   ITSx: `itsx = "ITSx"`, `organism = "all"`, `threads = 1L`,
#'   `only_full = TRUE`, `allow_partial = FALSE`. Partial regions require an
#'   explicit `allow_partial = TRUE`; `only_full = FALSE` alone does not accept
#'   them. A region must occur in ITSx's emitted marker FASTA and match the
#'   original sequence at the reported coordinates and orientation. Numeric
#'   coordinates alone are not evidence that ITSx emitted a valid region.
#'   Tools must already be installed; nothing is downloaded or installed.
#'
#' @return A list with `sequences` (named, forward-oriented extracted DNA),
#'   `coordinates` (one row per input/marker, except up to two evidence rows
#'   for ambiguous primer pairs), `flagged` (non-extracted coordinate rows), and
#'   `diagnostics` (method-specific execution information).
#'   Coordinates are 1-based, inclusive, on the original input, with start <=
#'   end, and exclude primers for the primer method. Fields include accession,
#'   marker, start, end, strand, forward_mismatches, reverse_mismatches, support,
#'   status, reason, output_id, model_coverage, evalue, and score.
#'   Status is `"extracted"` or `"flagged"`; success has an empty reason.
#'   Output IDs equal accessions for a single marker; multi-marker IDs use
#'   `accession|marker`. HMM and ITSx results explicitly have support `"hmm"`
#'   and `"itsx"` and do not establish PCR primer compatibility.
#'   ITSx rows additionally retain completeness and emitted-FASTA validation
#'   fields (including `itsx_completeness`, `itsx_flanks_complete`,
#'   `itsx_fasta_present`, and `itsx_fasta_match`) and reported boundary
#'   annotations, so partial, problematic, absent and mismatched regions can
#'   be distinguished from accepted output.
#' @export
extract_barcodes <- function(x, forward = NULL, reverse = NULL,
                             method = c("primers", "hmm", "itsx"),
                             marker = NULL, min_length = 1L, max_length = Inf,
                             ...) {
  method <- match.arg(method)
  x <- .extract_input(x)
  .extract_number(min_length, "min_length", 1, integer = TRUE)
  .extract_number(max_length, "max_length", min_length, finite = FALSE,
                  integer = TRUE)
  if (method == "primers") {
    return(.extract_primers(x, forward, reverse, marker, min_length,
                            max_length, ...))
  }
  if (!is.null(forward) || !is.null(reverse)) {
    stop("`forward` and `reverse` are only used with method = 'primers'. ",
         "Profile extraction does not verify PCR primer compatibility.",
         call. = FALSE)
  }
  if (is.null(marker)) marker <- if (method == "itsx") c("ITS1", "ITS2") else "barcode"
  .extract_markers(marker)
  if (method == "hmm") {
    if (length(marker) != 1L) stop("HMM extraction needs one `marker`.", call. = FALSE)
    .extract_hmm(x, marker, min_length, max_length, ...)
  } else {
    .extract_itsx(x, marker, min_length, max_length, ...)
  }
}

.extract_number <- function(x, name, lower, upper = Inf, finite = TRUE,
                            integer = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) ||
      (finite && !is.finite(x)) || x < lower || x > upper ||
      (integer && is.finite(x) && x != floor(x))) {
    stop("Invalid `", name, "`.", call. = FALSE)
  }
  invisible(x)
}

.extract_markers <- function(marker) {
  if (!is.character(marker) || !length(marker) || anyNA(marker) ||
      any(!nzchar(trimws(marker))) || anyDuplicated(marker)) {
    stop("`marker` must contain unique nonempty labels.", call. = FALSE)
  }
  invisible(marker)
}

# Do not use as_sequences(): duplicate accessions must not silently disappear.
# Keeping empty FASTA entries lets the coordinate audit account for every input.
.extract_input <- function(x) {
  if (is.character(x) && length(x) == 1L && is.null(names(x))) {
    if (is.na(x) || !file.exists(x)) {
      stop("Input FASTA file does not exist.", call. = FALSE)
    }
    x <- .extract_read_fasta(x)
  }
  if (!is.character(x) || !length(x) || is.null(names(x)) ||
      anyNA(names(x)) || any(!nzchar(trimws(names(x)))) ||
      anyDuplicated(names(x))) {
    stop("Input must be a named DNA vector or FASTA with unique nonempty IDs.",
         call. = FALSE)
  }
  toupper(x)
}

.extract_read_fasta <- function(file) {
  con <- if (grepl("\\.gz$", file, ignore.case = TRUE)) gzfile(file, "rt") else
    base::file(file, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  lines <- lines[nzchar(trimws(lines)) & !grepl("^\\s*;", lines)]
  headers <- which(startsWith(lines, ">"))
  if (!length(headers) || headers[1L] != 1L) {
    stop("Input does not look like a FASTA file: ", file, call. = FALSE)
  }
  ids <- sub("\\s.*$", "", trimws(substring(lines[headers], 2L)))
  ends <- c(headers[-1L] - 1L, length(lines))
  seqs <- vapply(seq_along(headers), function(i) {
    if (ends[i] <= headers[i]) return("")
    gsub("\\s", "", paste0(lines[seq.int(headers[i] + 1L, ends[i])],
                            collapse = ""))
  }, character(1))
  stats::setNames(seqs, ids)
}

.extract_valid_dna <- function(x) {
  !is.na(x) & nzchar(x) & grepl("^[ACGTRYSWKMBDHVN]+$", x)
}

.extract_rc <- function(x) {
  vapply(x, function(s) {
    paste0(rev(strsplit(chartr("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN", s),
                         "", fixed = TRUE)[[1L]]), collapse = "")
  }, character(1), USE.NAMES = FALSE)
}

.extract_row <- function(accession, marker, support, reason = "no_hit") {
  data.frame(accession = accession, marker = marker,
             start = NA_integer_, end = NA_integer_, strand = NA_character_,
             forward_mismatches = NA_integer_, reverse_mismatches = NA_integer_,
             support = support, status = "flagged", reason = reason,
             output_id = NA_character_, model_coverage = NA_real_,
             evalue = NA_real_, score = NA_real_, stringsAsFactors = FALSE)
}

.extract_result <- function(x, rows, markers, diagnostics = list()) {
  coordinates <- do.call(rbind, rows)
  rownames(coordinates) <- NULL
  ok <- coordinates$status == "extracted"
  ids <- if (length(markers) == 1L) coordinates$accession[ok] else
    paste(coordinates$accession[ok], coordinates$marker[ok], sep = "|")
  if (anyDuplicated(ids)) {
    stop("Output ID collision; use input IDs without conflicting '|marker' suffixes.",
         call. = FALSE)
  }
  coordinates$output_id[ok] <- ids
  sequences <- vapply(which(ok), function(i) {
    row <- coordinates[i, ]
    s <- substr(x[[row$accession]], row$start, row$end)
    if (row$strand == "-") .extract_rc(s) else s
  }, character(1))
  names(sequences) <- ids
  list(sequences = sequences, coordinates = coordinates,
       flagged = coordinates[!ok, , drop = FALSE], diagnostics = diagnostics)
}

# Reference ambiguity is never a verified match, even against a degenerate
# primer. This is deliberately stricter than nonempty IUPAC set intersection.
.extract_primer_hits <- function(sequence, primer, max_mismatches,
                                  reverse_binding = FALSE) {
  bases <- list(A = "A", C = "C", G = "G", T = "T", R = c("A", "G"),
                Y = c("C", "T"), S = c("C", "G"), W = c("A", "T"),
                K = c("G", "T"), M = c("A", "C"), B = c("C", "G", "T"),
                D = c("A", "G", "T"), H = c("A", "C", "T"),
                V = c("A", "C", "G"), N = c("A", "C", "G", "T"))
  p <- strsplit(primer, "", fixed = TRUE)[[1L]]
  count <- nchar(sequence) - length(p) + 1L
  if (count < 1L) return(data.frame(position = integer(), mismatches = integer()))
  positions <- seq_len(count)
  mm <- integer(count)
  terminal_ok <- rep(TRUE, count)
  terminal <- if (reverse_binding) seq_len(3L) else seq.int(length(p) - 2L, length(p))
  for (j in seq_along(p)) {
    bad <- !substring(sequence, positions + j - 1L, positions + j - 1L) %in% bases[[p[j]]]
    mm <- mm + bad
    if (j %in% terminal) terminal_ok <- terminal_ok & !bad
  }
  keep <- terminal_ok & mm <= max_mismatches
  data.frame(position = positions[keep], mismatches = mm[keep])
}

.extract_primers <- function(x, forward, reverse, marker, min_length, max_length,
                              max_mismatches = 2L) {
  .extract_number(max_mismatches, "max_mismatches", 0, integer = TRUE)
  valid_primers <- function(p) {
    is.character(p) && length(p) && !anyNA(p) &&
      all(nchar(p) >= 3L & grepl("^[ACGTRYSWKMBDHVN]+$", toupper(p)))
  }
  if (!valid_primers(forward) || !valid_primers(reverse) ||
      length(forward) != length(reverse)) {
    stop("Supply equally sized `forward` and `reverse` DNA primers (at least 3 bases).",
         call. = FALSE)
  }
  if (!is.null(names(forward)) && !is.null(names(reverse)) &&
      !identical(names(forward), names(reverse))) {
    stop("Named forward/reverse primers must have identical marker order.",
         call. = FALSE)
  }
  if (is.null(marker)) {
    marker <- if (!is.null(names(forward))) names(forward) else
      if (!is.null(names(reverse))) names(reverse) else
        if (length(forward) == 1L) "barcode" else paste0("marker", seq_along(forward))
  }
  .extract_markers(marker)
  if (length(marker) != length(forward)) {
    stop("Provide one marker label per primer pair.", call. = FALSE)
  }
  forward <- toupper(forward)
  reverse <- toupper(reverse)
  valid <- .extract_valid_dna(x)
  rows <- list()
  for (i in seq_along(x)) for (j in seq_along(marker)) {
    row <- .extract_row(names(x)[i], marker[j], "primers", "no_primer_pair")
    if (!valid[i]) {
      row$reason <- "invalid_dna"
      rows[[length(rows) + 1L]] <- row
      next
    }
    n <- nchar(x[i])
    candidates <- list()
    for (strand in c("+", "-")) {
      s <- if (strand == "+") unname(x[i]) else .extract_rc(x[i])
      fh <- .extract_primer_hits(s, forward[j], max_mismatches)
      rh <- .extract_primer_hits(s, .extract_rc(reverse[j]), max_mismatches,
                                 reverse_binding = TRUE)
      for (f in seq_len(nrow(fh))) {
        # Require at least one nucleotide strictly between the binding sites.
        rr <- which(rh$position > fh$position[f] + nchar(forward[j]))
        for (r in rr) {
          hit <- row
          a <- fh$position[f] + nchar(forward[j])
          b <- rh$position[r] - 1L
          hit$start <- if (strand == "+") a else n - b + 1L
          hit$end <- if (strand == "+") b else n - a + 1L
          hit$strand <- strand
          hit$forward_mismatches <- fh$mismatches[f]
          hit$reverse_mismatches <- rh$mismatches[r]
          hit$status <- "extracted"
          hit$reason <- ""
          candidates[[length(candidates) + 1L]] <- hit
          if (length(candidates) >= 2L) break
        }
        if (length(candidates) >= 2L) break
      }
      if (length(candidates) >= 2L) break
    }
    if (length(candidates) > 1L) {
      candidates <- lapply(candidates, function(z) {
        z$status <- "flagged"
        z$reason <- "multiple_primer_pairs"
        z
      })
    } else if (length(candidates) == 1L) {
      z <- candidates[[1L]]
      if (z$end - z$start + 1L < min_length ||
          z$end - z$start + 1L > max_length) {
        z$status <- "flagged"
        z$reason <- "length_out_of_range"
      }
      candidates[[1L]] <- z
    } else candidates <- list(row)
    rows <- c(rows, candidates)
  }
  .extract_result(x, rows, marker)
}
