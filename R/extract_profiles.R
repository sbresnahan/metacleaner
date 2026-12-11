# Optional tools are deliberately resolved only when their method is requested.
.extract_find_tool <- function(command) {
  if (!is.character(command) || length(command) != 1L || is.na(command) ||
      !nzchar(command)) stop("Executable must be a single path or name.", call. = FALSE)
  path <- unname(Sys.which(command))
  if (!nzchar(path) && file.exists(command) && file.access(command, 1L) == 0L) {
    path <- normalizePath(command, mustWork = TRUE)
  }
  if (!nzchar(path)) {
    stop("Required executable '", command, "' was not found. Install it separately ",
         "and put it on PATH, or supply its executable path. No automatic installation ",
         "is performed.", call. = FALSE)
  }
  path
}

.extract_run_tool <- function(command, args, stdout, stderr) {
  status <- tryCatch(
    suppressWarnings(system2(command, args = vapply(as.character(args), shQuote,
                                                    character(1)),
                             stdout = stdout, stderr = stderr, wait = TRUE)),
    error = function(e) {
      stop("Could not execute ", basename(command), ": ", conditionMessage(e),
           call. = FALSE)
    })
  if (!identical(as.integer(status), 0L)) {
    detail <- if (file.exists(stderr)) {
      paste(utils::tail(readLines(stderr, warn = FALSE), 15L), collapse = "\n")
    } else ""
    stop(basename(command), " failed (exit ", status, "). ",
         substr(detail, 1L, 4000L), call. = FALSE)
  }
  invisible(status)
}

.extract_write_fasta <- function(x, file) {
  writeLines(paste0(">", names(x), "\n", x), file, useBytes = TRUE)
  invisible(file)
}

.extract_model_length <- function(file) {
  if (!file.exists(file)) {
    stop("hmmbuild did not create its HMM profile.", call. = FALSE)
  }
  lines <- readLines(file, warn = FALSE)
  len <- grep("^LENG\\s+", lines, value = TRUE)
  value <- suppressWarnings(as.numeric(sub("^LENG\\s+", "", len)))
  if (length(value) != 1L || !is.finite(value) || value < 1 || value != floor(value)) {
    stop("HMMER profile lacks a valid, unique LENG field.", call. = FALSE)
  }
  value
}

# nhmmer --tblout: columns 5:6 = model positions; 7:8 = aligned
# target positions; column 11 = TARGET length, NOT model length.
.extract_parse_nhmmer <- function(file, model_length) {
  .extract_number(model_length, "model_length", 1, integer = TRUE)
  empty <- data.frame(target = character(), start = integer(), end = integer(),
                      strand = character(), model_coverage = numeric(),
                      evalue = numeric(), score = numeric(),
                      target_length = integer(), stringsAsFactors = FALSE)
  if (!file.exists(file)) stop("nhmmer did not create its hit table.", call. = FALSE)
  lines <- trimws(readLines(file, warn = FALSE))
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  if (!length(lines)) return(empty)
  rows <- lapply(lines, function(line) {
    z <- strsplit(line, "\\s+")[[1L]]
    bad <- function() stop("Malformed nhmmer --tblout row: ", line, call. = FALSE)
    if (length(z) < 15L) bad()
    vals <- suppressWarnings(as.numeric(z[c(5:11, 13:15)]))
    if (any(!is.finite(vals))) bad()
    h1 <- vals[1L]; h2 <- vals[2L]
    a <- vals[3L]; b <- vals[4L]; len <- vals[7L]
    if (any(vals[seq_len(7L)] != floor(vals[seq_len(7L)])) ||
        h1 < 1 || h2 < h1 || h2 > model_length || len < 1 ||
        min(a, b) < 1 || max(a, b) > len || vals[8L] < 0 ||
        !z[12L] %in% c("+", "-") ||
        (z[12L] == "+" && a > b) || (z[12L] == "-" && a < b)) bad()
    data.frame(target = z[1L], start = min(a, b), end = max(a, b),
               strand = z[12L], model_coverage = (h2 - h1 + 1) / model_length,
               evalue = vals[8L], score = vals[9L], target_length = len,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

.extract_best_profile_hit <- function(hits, coverage, evalue, tie_tolerance) {
  hits <- hits[hits$model_coverage >= coverage & hits$evalue <= evalue, , drop = FALSE]
  if (!nrow(hits)) return(list(hit = NULL, reason = "no_qualifying_profile_hit"))
  hits <- hits[order(-hits$score, hits$evalue, -hits$model_coverage), , drop = FALSE]
  # Redundant report lines at the same physical locus are not separate hits.
  hits <- hits[!duplicated(hits[c("start", "end", "strand")]), , drop = FALSE]
  top <- hits[abs(hits$score - hits$score[1L]) <= tie_tolerance, , drop = FALSE]
  if (nrow(top) != 1L) return(list(hit = NULL, reason = "ambiguous_profile_hits"))
  list(hit = top, reason = "")
}

.extract_exemplars <- function(sequences, maximum) {
  sequences <- unique(unname(sequences))
  sequences <- sequences[order(nchar(sequences), sequences)]
  if (length(sequences) > maximum) {
    sequences <- sequences[unique(round(seq(1L, length(sequences), length.out = maximum)))]
  }
  sequences
}

.extract_hmm <- function(x, marker, min_length, max_length, seeds = NULL,
                          iterations = c(10L, 5L, 5L, 3L, 3L),
                          coverage = c(1, .98, .95, .9, .65), evalue = .005,
                          max_exemplars = 100L, threads = 1L,
                          tie_tolerance = 1e-6, mafft = "mafft",
                          hmmbuild = "hmmbuild", nhmmer = "nhmmer") {
  if (is.null(seeds)) stop("HMM extraction requires pretrimmed `seeds`.", call. = FALSE)
  seeds <- .extract_input(seeds)
  if (!all(.extract_valid_dna(seeds))) {
    stop("HMM `seeds` must be nonempty ungapped IUPAC DNA.", call. = FALSE)
  }
  if (!is.numeric(iterations) || !length(iterations) || anyNA(iterations) ||
      any(!is.finite(iterations) | iterations < 1 | iterations != floor(iterations)) ||
      !is.numeric(coverage) || length(coverage) != length(iterations) ||
      anyNA(coverage) || any(!is.finite(coverage) | coverage <= 0 | coverage > 1)) {
    stop("`iterations` and `coverage` need equally sized positive integer and (0,1] series.",
         call. = FALSE)
  }
  .extract_number(evalue, "evalue", 0)
  .extract_number(max_exemplars, "max_exemplars", 1, integer = TRUE)
  .extract_number(threads, "threads", 1, integer = TRUE)
  .extract_number(tie_tolerance, "tie_tolerance", 0)
  tools <- lapply(list(mafft = mafft, hmmbuild = hmmbuild, nhmmer = nhmmer),
                  .extract_find_tool)
  wd <- tempfile("metacleaner-hmm-")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  files <- stats::setNames(file.path(wd, c("train.fa", "aligned.fa", "model.hmm",
                                          "targets.fa", "hits.tbl", "search.txt",
                                          "tool.stdout", "tool.stderr")),
                           c("train", "aligned", "model", "targets", "hits",
                             "report", "stdout", "stderr"))
  valid <- .extract_valid_dna(x)
  rows <- lapply(seq_along(x), function(i) {
    .extract_row(names(x)[i], marker, "hmm",
                 if (valid[i]) "no_profile_hit" else "invalid_dna")
  })
  aliases <- sprintf("seq%09d", seq_along(x))
  accepted <- rep(FALSE, length(x))
  extracted <- character()
  # Anchor seeds remain in every model. Additional examples occupy only the
  # remaining slots, so the alignment never grows with the full output DB.
  anchors <- .extract_exemplars(seeds, max_exemplars)
  training <- anchors
  history <- list()
  for (stage in seq_along(iterations)) {
    for (iteration in seq_len(iterations[stage])) {
      pending <- which(valid & !accepted)
      if (!length(pending)) break
      .extract_write_fasta(stats::setNames(training, paste0("train", seq_along(training))),
                            files[["train"]])
      .extract_run_tool(tools$mafft,
                         c("--quiet", "--auto", "--thread", threads, files[["train"]]),
                         files[["aligned"]], files[["stderr"]])
      if (!file.exists(files[["aligned"]]) || !file.size(files[["aligned"]])) {
        stop("MAFFT produced an empty alignment.", call. = FALSE)
      }
      writeLines(toupper(readLines(files[["aligned"]], warn = FALSE)), files[["aligned"]])
      .extract_run_tool(tools$hmmbuild,
                         c("--dna", "--cpu", threads, "--informat", "afa",
                           "-n", "barcode", files[["model"]], files[["aligned"]]),
                         files[["stdout"]], files[["stderr"]])
      model_length <- .extract_model_length(files[["model"]])
      .extract_write_fasta(stats::setNames(x[pending], aliases[pending]),
                            files[["targets"]])
      unlink(files[["hits"]])
      # No --watson/--crick restriction: nhmmer searches both strands.
      .extract_run_tool(tools$nhmmer,
                         c("--cpu", threads, "-E", evalue, "--tblout", files[["hits"]],
                           "-o", files[["report"]], files[["model"]], files[["targets"]]),
                         files[["stdout"]], files[["stderr"]])
      hits <- .extract_parse_nhmmer(files[["hits"]], model_length)
      if (nrow(hits)) {
        indices <- match(hits$target, aliases)
        if (anyNA(indices) || any(!indices %in% pending) ||
            any(hits$target_length != nchar(x[indices]))) {
          stop("nhmmer reported an unknown ID or inconsistent target length.", call. = FALSE)
        }
      }
      new <- character()
      for (i in pending) {
        h <- hits[hits$target == aliases[i], , drop = FALSE]
        best <- .extract_best_profile_hit(h, coverage[stage], evalue, tie_tolerance)
        rows[[i]] <- .extract_row(names(x)[i], marker, "hmm",
                                  if (nrow(h)) best$reason else "no_profile_hit")
        if (is.null(best$hit)) next
        h <- best$hit
        row <- rows[[i]]
        row$start <- h$start
        row$end <- h$end
        row$strand <- h$strand
        row$model_coverage <- h$model_coverage
        row$evalue <- h$evalue
        row$score <- h$score
        len <- h$end - h$start + 1L
        if (len < min_length || len > max_length) {
          row$reason <- "length_out_of_range"
        } else {
          row$status <- "extracted"
          row$reason <- ""
          accepted[i] <- TRUE
          s <- substr(x[i], h$start, h$end)
          new <- c(new, if (h$strand == "-") .extract_rc(s) else unname(s))
        }
        rows[[i]] <- row
      }
      history[[length(history) + 1L]] <- data.frame(
        stage = stage, iteration = iteration, coverage = coverage[stage],
        training_size = length(training), newly_extracted = length(new))
      if (!length(new)) break # convergence within this coverage stage
      extracted <- c(extracted, new)
      free <- max_exemplars - length(anchors)
      extra <- if (free > 0L) .extract_exemplars(setdiff(extracted, anchors), free) else
        character()
      training <- c(anchors, extra)
    }
  }
  .extract_result(x, rows, marker,
                   list(iterations = if (length(history)) do.call(rbind, history) else
                     data.frame(), max_exemplars = max_exemplars))
}

# Numeric positions are candidate intervals, NOT extraction decisions. ITSx can
# report them for broken sequences that it deliberately omits from region FASTA.
# Main/Compl (0/1) describes the oriented sequence used for these coordinates.
.extract_parse_itsx <- function(positions, details, markers, problems = NULL,
                                 include_missing = FALSE) {
  if (!file.exists(positions) || !file.exists(details)) {
    stop("ITSx did not create positions and detailed results; check ITSx installation/version.",
         call. = FALSE)
  }
  pos <- readLines(positions, warn = FALSE)
  det <- readLines(details, warn = FALSE)
  pos <- pos[nzchar(trimws(pos)) & !startsWith(pos, "#")]
  det <- det[nzchar(trimws(det)) & !startsWith(det, "#")]
  detail_rows <- strsplit(det, "\t", fixed = TRUE)
  orientation <- list()
  for (z in detail_rows) {
    if (length(z) < 4L || !z[4L] %in% c("0", "1")) {
      stop("Malformed ITSx detailed results (expected Main/Compl column 4).", call. = FALSE)
    }
    if (!is.null(orientation[[z[1L]]])) {
      stop("ITSx returned duplicate detailed-result IDs.", call. = FALSE)
    }
    orientation[[z[1L]]] <- if (z[4L] == "1") "-" else "+"
  }
  problem_text <- list()
  if (!is.null(problems) && file.exists(problems)) {
    for (line in readLines(problems, warn = FALSE)) {
      if (!nzchar(trimws(line)) || startsWith(line, "#")) next
      id <- sub("\t.*$", "", line)
      text <- if (grepl("\t", line, fixed = TRUE)) sub("^[^\t]*\t", "", line) else ""
      problem_text[[id]] <- paste(c(problem_text[[id]], text), collapse = "; ")
    }
  }
  interval <- function(text, len) {
    if (!grepl("^[0-9]+-[0-9]+$", text)) return(NULL)
    ab <- as.numeric(strsplit(text, "-", fixed = TRUE)[[1L]])
    if (any(!is.finite(ab)) || ab[1L] < 1 || ab[2L] < ab[1L] || ab[2L] > len) {
      stop("ITSx returned out-of-bounds region coordinates.", call. = FALSE)
    }
    ab
  }
  regions <- c("SSU", "ITS1", "5.8S", "ITS2", "LSU")
  rows <- list()
  for (line in pos) {
    z <- strsplit(line, "\t", fixed = TRUE)[[1L]]
    if (length(z) < 3L || is.null(orientation[[z[1L]]])) {
      stop("ITSx positions lack a matching strand record.", call. = FALSE)
    }
    len <- suppressWarnings(as.numeric(sub("\\s.*$", "", z[2L])))
    if (is.na(len) || !is.finite(len) || len < 1 || len != floor(len)) {
      stop("Malformed ITSx input length.", call. = FALSE)
    }
    strand <- orientation[[z[1L]]]
    fields <- stats::setNames(rep("Not reported", length(regions)), regions)
    used <- c(1L, 2L)
    for (region in regions) {
      prefix <- paste0(region, ":")
      at <- which(startsWith(z, prefix))
      if (length(at) > 1L || (region %in% markers && length(at) != 1L)) {
        stop("ITSx positions lack unique ", region, " field.", call. = FALSE)
      }
      if (length(at)) {
        fields[[region]] <- trimws(substring(z[at], nchar(prefix) + 1L))
        used <- c(used, at)
      }
    }
    annotation <- paste(z[setdiff(seq_along(z), used)], collapse = "\t")
    problem <- problem_text[[z[1L]]]
    if (is.null(problem)) problem <- ""
    # Any positions warning is quarantined, even with allow_partial = TRUE.
    # Missing unrelated flanks in .problematic.txt alone do not reject a marker.
    problematic <- nzchar(trimws(annotation)) ||
      grepl("broken|chimer|overlap|reorder|too long", problem, ignore.case = TRUE)
    bounds <- lapply(fields, interval, len = len)
    for (marker in markers) {
      ab <- bounds[[marker]]
      if (is.null(ab) && !include_missing) next
      at <- match(marker, regions)
      left <- if (at > 1L) bounds[[at - 1L]] else NULL
      right <- if (at < length(regions)) bounds[[at + 1L]] else NULL
      # Require two *observed*, adjacent boundaries, not a guessed input edge.
      # SSU/LSU have no outer boundary in ITSx metadata and remain partial.
      flanks_complete <- !is.null(ab) && !is.null(left) && !is.null(right) &&
        left[2L] == ab[1L] - 1 && right[1L] == ab[2L] + 1
      completeness <- if (identical(fields[[marker]], "Not found")) "not_found" else
        if (flanks_complete && !problematic) "complete" else "partial"
      start <- end <- NA_real_
      if (!is.null(ab)) {
        start <- if (strand == "+") ab[1L] else len - ab[2L] + 1L
        end <- if (strand == "+") ab[2L] else len - ab[1L] + 1L
      }
      rows[[length(rows) + 1L]] <- data.frame(
        target = z[1L], marker = marker, start = start, end = end,
        strand = strand, target_length = len,
        itsx_region = fields[[marker]],
        itsx_left_flank = if (at > 1L) fields[[at - 1L]] else "Not reported",
        itsx_right_flank = if (at < length(regions)) fields[[at + 1L]] else "Not reported",
        itsx_flanks_complete = flanks_complete, itsx_completeness = completeness,
        itsx_annotation = annotation, itsx_problem = problem,
        itsx_problematic = problematic, stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(data.frame(
    target = character(), marker = character(), start = numeric(), end = numeric(),
    strand = character(), target_length = numeric(),
    itsx_region = character(), itsx_left_flank = character(), itsx_right_flank = character(),
    itsx_flanks_complete = logical(), itsx_completeness = character(),
    itsx_annotation = character(), itsx_problem = character(),
    itsx_problematic = logical(), stringsAsFactors = FALSE))
  do.call(rbind, rows)
}

.extract_itsx <- function(x, marker, min_length, max_length, itsx = "ITSx",
                           organism = "all", threads = 1L,
                           only_full = TRUE, allow_partial = FALSE) {
  if (any(!marker %in% c("SSU", "ITS1", "5.8S", "ITS2", "LSU"))) {
    stop("ITSx markers must be SSU, ITS1, 5.8S, ITS2 or LSU.", call. = FALSE)
  }
  if (!is.character(organism) || length(organism) != 1L || is.na(organism) ||
      !nzchar(organism)) stop("Invalid ITSx `organism`.", call. = FALSE)
  .extract_number(threads, "threads", 1, integer = TRUE)
  for (option in c("only_full", "allow_partial")) {
    value <- get(option)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      stop("`", option, "` must be TRUE or FALSE.", call. = FALSE)
    }
  }
  tool <- .extract_find_tool(itsx)
  wd <- tempfile("metacleaner-itsx-")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  prefix <- file.path(wd, "regions")
  input <- file.path(wd, "input.fa")
  aliases <- sprintf("seq%09d", seq_along(x))
  valid <- .extract_valid_dna(x)
  rows <- list()
  hits <- NULL
  emitted <- stats::setNames(rep(list(character()), length(marker)), marker)
  if (any(valid)) {
    .extract_write_fasta(stats::setNames(x[valid], aliases[valid]), input)
    .extract_run_tool(tool,
                       c("-i", input, "-o", prefix, "-t", organism, "--cpu", threads,
                         "--preserve", "T", "--complement", "T", "--positions", "T",
                         "--detailed_results", "T", "--only_full",
                         if (only_full) "T" else "F", "--save_regions",
                         paste(marker, collapse = ",")),
                       file.path(wd, "stdout"), file.path(wd, "stderr"))
    hits <- .extract_parse_itsx(paste0(prefix, ".positions.txt"),
                                paste0(prefix, ".extraction.results"), marker,
                                problems = paste0(prefix, ".problematic.txt"),
                                include_missing = TRUE)
    if (nrow(hits)) {
      indices <- match(hits$target, aliases)
      if (anyNA(indices) || any(!valid[indices]) ||
          any(hits$target_length != nchar(x[indices]))) {
        stop("ITSx returned unknown IDs or inconsistent input lengths.", call. = FALSE)
      }
    }
    for (m in marker) {
      fasta <- paste0(prefix, ".", m, ".fasta")
      # ITSx can produce empty files, or omit a region file entirely.
      if (file.exists(fasta) && file.size(fasta) > 0) {
        emitted[[m]] <- .extract_read_fasta(fasta)
        if (any(!names(emitted[[m]]) %in% aliases[valid])) {
          stop("ITSx region FASTA contains unknown input IDs.", call. = FALSE)
        }
      }
    }
  }
  for (i in seq_along(x)) for (m in marker) {
    row <- .extract_row(names(x)[i], m, "itsx",
                         if (valid[i]) "no_itsx_region" else "invalid_dna")
    row$itsx_region <- row$itsx_left_flank <- row$itsx_right_flank <- NA_character_
    row$itsx_flanks_complete <- FALSE
    row$itsx_completeness <- "not_found"
    row$itsx_annotation <- row$itsx_problem <- ""
    row$itsx_problematic <- FALSE
    # Membership must be exact, marker-specific and unique, not a recycled
    # logical vector or membership in the union of different region files.
    members <- which(names(emitted[[m]]) == aliases[i])
    row$itsx_fasta_present <- length(members) > 0L
    row$itsx_fasta_match <- NA
    h <- if (is.null(hits)) NULL else
      hits[hits$target == aliases[i] & hits$marker == m, , drop = FALSE]
    if (!is.null(h) && nrow(h) > 1L) {
      row$reason <- "ambiguous_itsx_regions"
    } else if (!is.null(h) && nrow(h) == 1L) {
      row$start <- h$start
      row$end <- h$end
      row$strand <- h$strand
      metadata <- grep("^itsx_", names(h), value = TRUE)
      row[metadata] <- h[metadata]
      if (!is.na(h$start) && !is.na(h$end)) {
        len <- h$end - h$start + 1L
        if (!length(members)) {
          row$reason <- "itsx_region_not_emitted"
        } else if (length(members) != 1L) {
          row$reason <- "ambiguous_itsx_fasta"
        } else {
          expected <- substr(x[[i]], h$start, h$end)
          if (h$strand == "-") expected <- .extract_rc(expected)
          row$itsx_fasta_match <- identical(unname(emitted[[m]][members]), expected)
          if (!row$itsx_fasta_match) {
            row$reason <- "itsx_fasta_mismatch"
          } else if (h$itsx_problematic) {
            row$reason <- "problematic_itsx_region"
          } else if (h$itsx_completeness != "complete" && !allow_partial) {
            row$reason <- "partial_itsx_region"
          } else if (len < min_length || len > max_length) {
            row$reason <- "length_out_of_range"
          } else {
            row$status <- "extracted"
            row$reason <- ""
          }
        }
      }
    }
    rows[[length(rows) + 1L]] <- row
  }
  .extract_result(x, rows, marker, list(
    only_full = only_full, allow_partial = allow_partial,
    support = "ITSx profile metadata and matching emitted region FASTA; not PCR confirmation",
    completeness = paste("complete requires two numeric adjacent flanks and no positions",
                         "warning; other emitted intervals are partial, never PCR-primary")))
}
