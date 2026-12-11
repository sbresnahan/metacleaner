# Internal NCBI download engine --------------------------------------------
# Implements the resumable, manifest-bound download contract documented in
# download_ncbi_sequences(): frozen accession manifests, validated local batch
# files with checksum receipts, a writer lock, cooperative time limits and
# checkpoint callbacks. Nothing here is exported.

# --- validation -------------------------------------------------------------

.ncbi_scalar_string <- function(x, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    stop(sprintf("`%s` must be a single non-empty character string.", name),
         call. = FALSE)
  }
  invisible(x)
}

.ncbi_integer <- function(x, name, min = -Inf, max = Inf) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || is.nan(x) ||
      x != floor(x) || x < min || x > max) {
    stop(sprintf("`%s` must be a single whole number between %s and %s.",
                 name, min, max), call. = FALSE)
  }
  invisible(as.integer(x))
}

.ncbi_arguments <- function(term, manifest, max_records, api_key, retries) {
  .ncbi_scalar_string(term, "term")
  .ncbi_scalar_string(manifest, "manifest")
  check_number(max_records, "max_records", 1)
  if (!is.character(api_key) || length(api_key) != 1L || is.na(api_key)) {
    stop("`api_key` must be a single character string (possibly empty).",
         call. = FALSE)
  }
  .ncbi_integer(retries, "retries", 1, 100)
  invisible(NULL)
}

.ncbi_control <- function(time_limit, checkpoint) {
  if (!is.numeric(time_limit) || length(time_limit) != 1L || is.na(time_limit) ||
      time_limit < 0) {
    stop("`time_limit` must be a single non-negative number of seconds or Inf.",
         call. = FALSE)
  }
  if (!is.null(checkpoint) &&
      (!is.function(checkpoint) || length(formals(checkpoint)) == 0L)) {
    stop("`checkpoint` must be NULL or a function that accepts one argument.",
         call. = FALSE)
  }
  list(time_limit = time_limit, checkpoint = checkpoint, started = Sys.time())
}

.ncbi_path <- function(p) {
  normalizePath(.ncbi_scalar_string(p, "path"), mustWork = FALSE, winslash = "/")
}

# The output FASTA, its batch-state directory and the manifest must not collide.
.ncbi_check_paths <- function(file, manifest) {
  if (identical(file, manifest)) {
    stop("`file` and `manifest` must be different paths.", call. = FALSE)
  }
  if (startsWith(manifest, paste0(file, ".ncbi"))) {
    stop("`manifest` must not be inside the output's batch-state directory.",
         call. = FALSE)
  }
  if (startsWith(file, paste0(manifest, ".d"))) {
    stop("`file` must not be inside the manifest's data directory.",
         call. = FALSE)
  }
  invisible(NULL)
}

# --- small utilities ---------------------------------------------------------

# md5 of a character string (base tools only; no digest dependency)
.ncbi_digest <- function(x) {
  if (length(x) > 1L) x <- paste(x, collapse = "\n")
  tmp <- tempfile()
  on.exit(unlink(tmp), add = TRUE)
  writeLines(encodable <- enc2utf8(x), tmp, useBytes = TRUE)
  unname(tools::md5sum(tmp))
}

# Atomic RDS/file writes: never open published state in append mode
.ncbi_write_atomic <- function(object, path, rds = TRUE) {
  tmp <- paste0(path, ".tmp")
  if (rds) saveRDS(object, tmp) else writeLines(object, tmp, useBytes = TRUE)
  if (!file.rename(tmp, path)) {
    stop("Could not atomically publish ", path, call. = FALSE)
  }
  invisible(path)
}

# Writer lock: a .lock directory beside the batch state. A stale lock older
# than 24 h (e.g. after a crash) is reclaimed.
.ncbi_acquire_lock <- function(state_dir) {
  lock <- file.path(state_dir, "lock.d")
  if (dir.exists(lock)) {
    age <- as.numeric(difftime(Sys.time(), file.mtime(lock), units = "hours"))
    if (age < 24) {
      stop("Another metacleaner download appears to be writing to this output ",
           "(lock found). If that is wrong, remove ", lock, " and retry.",
           call. = FALSE)
    }
    unlink(lock, recursive = TRUE)
  }
  if (!dir.create(lock, showWarnings = FALSE)) {
    stop("Could not acquire the writer lock at ", lock, call. = FALSE)
  }
  lock
}

# Cooperative time limit: the first new unit of work in a call is always
# allowed, even with time_limit = 0; later units check the clock.
.ncbi_time_exceeded <- function(control, first_done) {
  if (!first_done || is.infinite(control$time_limit)) return(FALSE)
  as.numeric(difftime(Sys.time(), control$started, units = "secs")) >
    control$time_limit
}

.ncbi_elapsed <- function(control) {
  as.numeric(difftime(Sys.time(), control$started, units = "secs"))
}

# Progress list with every field documented in download_ncbi_sequences()
.ncbi_progress <- function(control, phase, manifest_ready, index, batches, count,
                           completed, total, reason, freeze_id, dataset_id,
                           file_p, manifest_p, state_p, batch_p, receipt_p) {
  p <- list(phase = phase, complete = identical(reason, "complete") && phase == "download",
            manifest_ready = manifest_ready, index = index, batches = batches,
            count = count, completed = completed, total = total,
            elapsed = .ncbi_elapsed(control), reason = reason,
            freeze_id = freeze_id, dataset_id = dataset_id,
            paths = list(file = file_p, manifest = manifest_p,
                         manifest_data = paste0(manifest_p, ".d"),
                         state = state_p, batch = batch_p, receipt = receipt_p,
                         progress = NULL))
  if (is.null(control$checkpoint)) return(p)
  tmp <- tempfile()
  saveRDS(p, tmp)
  final <- if (is.null(state_p)) NULL else file.path(dirname(state_p), "progress.rds")
  if (!is.null(final)) {
    if (!file.rename(tmp, final)) unlink(tmp)
    p$paths$progress <- final
  } else {
    unlink(tmp)
  }
  control$checkpoint(p)
  invisible(p)
}

# --- manifest freezing -------------------------------------------------------

# Freeze the accession.version manifest for a search term. Returns the
# manifest (a list), or an ncbi_retrieval_progress list when the cooperative
# time limit pauses manifest freezing.
.ncbi_freeze_manifest <- function(term, manifest, batch_cap, max_records, api_key,
                                  verbose, retries, control, file_p) {
  if (nzchar(api_key)) rentrez::set_entrez_key(api_key)
  if (file.exists(manifest)) {
    m <- readRDS(manifest)
    if (!identical(m$format, "metacleaner-manifest-1") || !isTRUE(m$complete)) {
      stop("An incomplete legacy manifest freeze exists at ", manifest,
           ". Incomplete accession-history freezes require a fresh manifest path.",
           call. = FALSE)
    }
    if (!identical(m$term, term) || !identical(m$max_records, max_records)) {
      stop("The existing manifest must match `term` and `max_records` exactly. ",
           "Choose a new manifest path for the new search.", call. = FALSE)
    }
    return(m)
  }
  data_dir <- paste0(manifest, ".d")
  dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
  freeze_file <- file.path(data_dir, "freezing.rds")
  fz <- if (file.exists(freeze_file)) readRDS(freeze_file) else NULL
  if (!is.null(fz) && (!identical(fz$term, term) ||
                       !identical(fz$max_records, max_records))) {
    stop("An unfinished manifest freeze for a different search exists at ",
         freeze_file, ". Choose a fresh manifest path.", call. = FALSE)
  }
  if (is.null(fz)) {
    s <- with_retry(function() {
      rentrez::entrez_search(db = "nuccore", term = term, use_history = TRUE,
                             retmax = 0)
    }, retries)
    count <- suppressWarnings(as.numeric(s$count))
    if (length(count) != 1L || is.na(count)) {
      stop("NCBI did not return a usable record count for the search.",
           call. = FALSE)
    }
    total <- min(count, max_records)
    msg(verbose, "NCBI search found ", count, " record(s); freezing a manifest for ",
        total, ".")
    fz <- list(term = term, max_records = max_records, total = total,
               web_env = s$web_env$WebEnv, query_key = s$web_env$QueryKey,
               uids = character(0), summaries = list(), complete = FALSE)
  }
  # Reuse of the original history: if NCBI has expired it, a fresh path is needed.
  history_dead <- FALSE
  if (fz$total > 0 && length(fz$uids) < fz$total) {
    repeat {
      start <- length(fz$uids)
      if (start >= fz$total) break
      if (.ncbi_time_exceeded(control, start > 0L)) {
        .ncbi_save_freeze(fz, freeze_file)
        return(.ncbi_pause_progress(control, "manifest", m_path = manifest,
                                    file_p = file_p))
      }
      n <- as.integer(min(batch_cap, fz$total - start))
      chunk <- tryCatch(with_retry(function() {
        rentrez::entrez_search(db = "nuccore", term = term, use_history = TRUE,
                               WebEnv = fz$web_env, query_key = fz$query_key,
                               retstart = start, retmax = n)
      }, retries), error = function(e) e)
      if (inherits(chunk, "error")) {
        history_dead <- TRUE
        break
      }
      got <- as.character(chunk$ids)
      if (!length(got)) {
        history_dead <- TRUE
        break
      }
      fz$uids <- c(fz$uids, got)
      .ncbi_save_freeze(fz, freeze_file)
      ncbi_pause()
    }
    if (history_dead && length(fz$uids) < fz$total) {
      stop("The frozen NCBI search history has expired or changed. ",
           "Delete ", manifest, " and its .d directory, or choose a fresh ",
           "manifest path, and start the freeze again.", call. = FALSE)
    }
  }
  # Resolve accession.version and declared length with explicit ESummary calls.
  pending <- fz$uids[!fz$uids %in% names(fz$summaries)]
  chunk_size <- 500L
  while (length(pending)) {
    if (.ncbi_time_exceeded(control, length(fz$summaries) > 0L)) {
      .ncbi_save_freeze(fz, freeze_file)
      return(.ncbi_pause_progress(control, "manifest", m_path = manifest,
                                  file_p = file_p))
    }
    take <- utils::head(pending, chunk_size)
    sm <- with_retry(function() {
      rentrez::entrez_summary(db = "nuccore", id = take)
    }, retries)
    sm_list <- if (length(take) == 1L) list(sm) else sm
    for (k in seq_along(take)) {
      one <- sm_list[[k]]
      accver <- one$accessionversion
      if (is.null(accver) || !nzchar(accver)) accver <- one$caption
      fz$summaries[[take[k]]] <- list(
        accver = accver,
        length = suppressWarnings(as.integer(one$slen)))
    }
    .ncbi_save_freeze(fz, freeze_file)
    pending <- fz$uids[!fz$uids %in% names(fz$summaries)]
    ncbi_pause()
  }
  accvers <- vapply(fz$uids, function(u) fz$summaries[[u]]$accver, character(1))
  lengths <- vapply(fz$uids, function(u) fz$summaries[[u]]$length, integer(1))
  bad <- is.na(accvers) | !nzchar(accvers) | is.na(lengths) | lengths < 1
  if (any(bad)) {
    stop("NCBI summaries did not resolve ", sum(bad), " record(s) to an ",
         "accession.version and length. Try freezing again later.", call. = FALSE)
  }
  m <- list(format = "metacleaner-manifest-1", complete = TRUE,
            term = term, max_records = max_records, batch_cap = batch_cap,
            count = length(accvers), uids = fz$uids, accvers = unname(accvers),
            lengths = unname(lengths),
            freeze_id = .ncbi_digest(c(term, format(max_records), fz$web_env %||% "")),
            dataset_id = .ncbi_digest(fz$uids),
            created_utc = format(Sys.time(), tz = "UTC"))
  .ncbi_write_atomic(m, manifest)
  unlink(freeze_file)
  .ncbi_progress(control, phase = "manifest", manifest_ready = TRUE, index = NA_integer_,
                 batches = NA_integer_, count = 0L, completed = m$count,
                 total = m$count, reason = "complete", freeze_id = m$freeze_id,
                 dataset_id = m$dataset_id, file_p = file_p, manifest_p = manifest,
                 state_p = manifest, batch_p = NULL, receipt_p = NULL)
  msg(verbose, "Manifest frozen: ", m$count, " accession.version record(s).")
  m
}

.ncbi_read_state <- function(manifest) {
  m <- readRDS(manifest)
  if (!identical(m$format, "metacleaner-manifest-1") || !isTRUE(m$complete)) {
    stop("The file at ", manifest, " is not a complete frozen accession manifest.",
         call. = FALSE)
  }
  m
}

.ncbi_save_freeze <- function(fz, freeze_file) {
  .ncbi_write_atomic(fz, freeze_file)
  invisible(NULL)
}

.ncbi_pause_progress <- function(control, phase, m_path, file_p) {
  .ncbi_progress(control, phase = phase, manifest_ready = FALSE,
                 index = NA_integer_, batches = NA_integer_, count = 0L,
                 completed = 0L, total = NA_integer_, reason = "time_limit",
                 freeze_id = NULL, dataset_id = NULL, file_p = file_p,
                 manifest_p = m_path, state_p = m_path, batch_p = NULL,
                 receipt_p = NULL)
}

# --- batch download ----------------------------------------------------------

# Fetch TSeq XML for a set of uids, splitting transport requests so that no
# request URL becomes too long.
.ncbi_fetch_records <- function(uids, retries) {
  out <- character(0)
  start <- 1L
  while (start <= length(uids)) {
    n <- 1L
    while (n < length(uids) - start + 1L &&
           n < 1000L &&
           sum(nchar(uids[start:(start + n)])) + 8L * n < 4000L) {
      n <- n + 1L
    }
    take <- uids[start:(start + n - 1L)]
    txt <- with_retry(function() {
      rentrez::entrez_fetch(db = "nuccore", id = take, rettype = "fasta",
                            retmode = "xml")
    }, retries)
    out <- c(out, txt)
    start <- start + n
    ncbi_pause()
  }
  paste(out, collapse = "\n")
}

# Parse TSeqSet XML into a named character vector: accession.version -> sequence
.ncbi_parse_tseq <- function(txt, expected_accvers, expected_lengths) {
  doc <- xml2::read_xml(txt)
  nodes <- xml2::xml_find_all(doc, "//*[local-name()='TSeq']")
  accvers <- xml2::xml_text(xml2::xml_find_first(nodes, "./*[local-name()='TSeq_accver']"))
  seqs <- xml2::xml_text(xml2::xml_find_first(nodes, "./*[local-name()='TSeq_sequence']"))
  declared <- suppressWarnings(
    as.integer(xml2::xml_text(xml2::xml_find_first(nodes, "./*[local-name()='TSeq_length']"))))
  if (any(is.na(accvers)) || any(is.na(seqs)) || length(accvers) != length(nodes)) {
    stop("NCBI returned malformed sequence XML; the batch was not accepted.",
         call. = FALSE)
  }
  # NCBI does not guarantee fetch order: reorder to the manifest, and fail if
  # the returned records are not exactly the expected ones.
  keep <- match(as.character(expected_accvers), as.character(accvers))
  if (anyNA(keep) || length(keep) != length(expected_accvers) ||
      anyDuplicated(accvers)) {
    stop("NCBI returned records that do not match the frozen manifest ",
         "(accession.version mismatch). The batch was not accepted.",
         call. = FALSE)
  }
  seqs <- seqs[keep]
  if (any(is.na(declared[keep])) || any(is.na(seqs)) ||
      !identical(as.integer(nchar(seqs)), as.integer(declared[keep])) ||
      !identical(as.integer(declared[keep]), as.integer(expected_lengths))) {
    stop("NCBI returned truncated sequence data (declared length mismatch). ",
         "The batch was not accepted.", call. = FALSE)
  }
  names(seqs) <- accvers[keep]
  seqs
}

# Download every manifest record in validated batches, then assemble and
# publish the output FASTA. Returns an ncbi_retrieval_progress list when the
# cooperative time limit pauses the download.
.ncbi_download_manifest <- function(m, manifest, file_p, batch_size, resume,
                                    api_key, verbose, retries, control) {
  if (nzchar(api_key)) rentrez::set_entrez_key(api_key)
  state_dir <- paste0(file_p, ".ncbi")
  dir.create(state_dir, showWarnings = FALSE, recursive = TRUE)
  lock <- .ncbi_acquire_lock(state_dir)
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  state_file <- file.path(state_dir, "state.rds")
  # resume = TRUE with no validated state simply starts a fresh download;
  # resuming a file that exists without state is refused in
  # download_ncbi_sequences().
  state <- if (resume && file.exists(state_file)) readRDS(state_file) else NULL
  if (!is.null(state)) {
    if (!identical(state$format, "metacleaner-batches-1") ||
        !identical(state$dataset_id, m$dataset_id)) {
      stop("The existing batch state was built from a different manifest. ",
           "Choose a new output file.", call. = FALSE)
    }
    if (!identical(as.integer(state$batch_size), as.integer(batch_size))) {
      stop("Changing `batch_size` on resume is an error. Resume with ",
           state$batch_size, " or choose a new output file.", call. = FALSE)
    }
  } else {
    state <- list(format = "metacleaner-batches-1", dataset_id = m$dataset_id,
                  batch_size = as.integer(batch_size), batches = list())
  }
  starts <- seq(1L, m$count, by = batch_size)
  n_batches <- length(starts)
  first_new <- TRUE
  for (b in seq_len(n_batches)) {
    i <- starts[b]
    j <- min(i + batch_size - 1L, m$count)
    name <- sprintf("batch_%05d", b)
    batch_p <- file.path(state_dir, paste0(name, ".fasta"))
    receipt_p <- paste0(batch_p, ".md5")
    have <- !is.null(state$batches[[name]])
    if (have) {
      rec <- state$batches[[name]]
      ok <- file.exists(batch_p) &&
        identical(unname(tools::md5sum(batch_p)), rec$md5)
      if (ok) {
        seqs <- .ncbi_revalidate_batch(batch_p, m, i, j)
      } else {
        ok <- FALSE
      }
      if (!ok) {
        msg(verbose, "Batch ", b, " failed revalidation; downloading it again.")
        have <- FALSE
      }
    }
    if (!have) {
      if (.ncbi_time_exceeded(control, !first_new)) {
        .ncbi_progress(control, phase = "download", manifest_ready = TRUE,
                       index = b, batches = n_batches, count = 0L,
                       completed = length(unlist(state$batches)) ,
                       total = m$count, reason = "time_limit",
                       freeze_id = m$freeze_id, dataset_id = m$dataset_id,
                       file_p = file_p, manifest_p = manifest, state_p = state_file,
                       batch_p = NULL, receipt_p = NULL)
        return(.ncbi_pause_download(control, m, manifest, file_p, state_file,
                                    b, n_batches))
      }
      txt <- .ncbi_fetch_records(m$uids[i:j], retries)
      seqs <- .ncbi_parse_tseq(txt, m$accvers[i:j], m$lengths[i:j])
      lines <- as.vector(rbind(paste0(">", names(seqs)), seqs))
      .ncbi_write_atomic(lines, batch_p, rds = FALSE)
      .ncbi_write_atomic(unname(tools::md5sum(batch_p)), receipt_p, rds = FALSE)
      state$batches[[name]] <- list(md5 = unname(tools::md5sum(batch_p)),
                                    i = i, j = j)
      .ncbi_write_atomic(state, state_file)
      first_new <- FALSE
      msg(verbose, sprintf("  batch %d / %d (%d / %d records)", b, n_batches,
                           j, m$count))
      .ncbi_progress(control, phase = "download", manifest_ready = TRUE,
                     index = b, batches = n_batches, count = j - i + 1L,
                     completed = j, total = m$count, reason = "batch",
                     freeze_id = m$freeze_id, dataset_id = m$dataset_id,
                     file_p = file_p, manifest_p = manifest, state_p = state_file,
                     batch_p = batch_p, receipt_p = receipt_p)
    }
  }
  # Finalization is never interrupted by the time limit (pending finalization
  # is allowed even with time_limit = 0).
  if (!file.exists(file_p) || as.numeric(file.info(file_p)$size) == 0L ||
      !identical(state$published_md5, unname(tools::md5sum(file_p)))) {
    parts <- unlist(lapply(names(state$batches), function(nm) {
      readLines(file.path(state_dir, paste0(nm, ".fasta")), warn = FALSE)
    }), use.names = FALSE)
    tmp <- tempfile()
    writeLines(parts, tmp, useBytes = TRUE)
    if (!file.rename(tmp, file_p)) {
      stop("Could not publish the assembled FASTA to ", file_p, call. = FALSE)
    }
    state$published_md5 <- unname(tools::md5sum(file_p))
    state$complete <- TRUE
    .ncbi_write_atomic(state, state_file)
    .ncbi_write_atomic(state$published_md5, file.path(state_dir, "output.md5"),
                       rds = FALSE)
    .ncbi_progress(control, phase = "download", manifest_ready = TRUE,
                   index = NA_integer_, batches = n_batches, count = 0L,
                   completed = m$count, total = m$count, reason = "complete",
                   freeze_id = m$freeze_id, dataset_id = m$dataset_id,
                   file_p = file_p, manifest_p = manifest, state_p = state_file,
                   batch_p = NULL, receipt_p = NULL)
    msg(verbose, "Published ", file_p, " with ", m$count, " record(s).")
  }
  invisible(m$count)
}

# Re-check an existing batch against the manifest (resume path)
.ncbi_revalidate_batch <- function(batch_p, m, i, j) {
  lines <- readLines(batch_p, warn = FALSE)
  if (length(lines) != 2L * (j - i + 1L)) {
    stop("Batch ", batch_p, " does not hold the expected records.", call. = FALSE)
  }
  accvers <- sub("^>", "", lines[seq(1L, length(lines), by = 2L)])
  seqs <- lines[seq(2L, length(lines), by = 2L)]
  if (!identical(accvers, m$accvers[i:j]) ||
      !identical(as.integer(nchar(seqs)), as.integer(m$lengths[i:j]))) {
    stop("Batch ", batch_p, " does not match the frozen manifest.", call. = FALSE)
  }
  invisible(seqs)
}

.ncbi_pause_download <- function(control, m, manifest, file_p, state_file, index,
                                 n_batches) {
  .ncbi_progress(control, phase = "download", manifest_ready = TRUE,
                 index = index, batches = n_batches, count = 0L,
                 completed = NA_integer_, total = m$count, reason = "time_limit",
                 freeze_id = m$freeze_id, dataset_id = m$dataset_id,
                 file_p = file_p, manifest_p = manifest, state_p = state_file,
                 batch_p = NULL, receipt_p = NULL)
}

# `%||%` is available in R >= 4.4; provide it for older R per DESCRIPTION
`%||%` <- function(a, b) if (is.null(a)) b else a
