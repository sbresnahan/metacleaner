#' Download sequences from NCBI GenBank
#'
#' Downloads all NCBI Nucleotide records that match a search term (written
#' exactly as you would type it on the NCBI website) to a FASTA file, in
#' batches. Requires an internet connection and the suggested packages
#' \pkg{rentrez} and \pkg{xml2}.
#'
#' Large downloads can take a long time. If a download is interrupted, run
#' the same command again with `resume = TRUE` to continue where it stopped.
#' An NCBI API key (free, see <https://account.ncbi.nlm.nih.gov/>)
#' makes downloads faster.
#'
#' @param term NCBI Nucleotide search term, e.g.
#'   `'(ITS2) AND Embryophyta[Organism] AND ("0"[SLEN] : "10000"[SLEN])'`.
#' @param file Output FASTA file.
#' @param batch_size Records per validated local batch (max 10000). Default
#'   500. Transport requests may be smaller to bound request URL sizes.
#' @param max_records Maximum number of records to download. Default: all.
#' @param resume Resume from validated, manifest-bound batch files, never by
#'   counting or appending to an existing FASTA. If `FALSE` (default), existing
#'   output or batch state is an error.
#' @param api_key Optional NCBI API key. Defaults to the `ENTREZ_KEY`
#'   environment variable.
#' @param verbose Print progress. Default `TRUE`.
#' @param manifest Frozen accession.version manifest RDS path. Defaults to
#'   `paste0(file, ".manifest.rds")`. Its adjacent `.d` directory must be kept.
#'   An existing manifest must match `term` and `max_records` exactly.
#' @param retries Maximum attempts per request, including malformed responses.
#'   Default 4.
#' @param time_limit Non-negative elapsed wall-clock seconds per call, or `Inf`
#'   (default). This is a cooperative limit, checked at validated batch
#'   boundaries, including accession-manifest freezing. At least one new batch
#'   (or pending finalization) is allowed per call, even with `0`. Requests,
#'   retries, validation of existing state, callbacks and final FASTA assembly
#'   are not interrupted and can overrun the limit.
#' @param checkpoint Optional function of one argument, a progress list. Called
#'   after a new batch and its checksum receipt have been atomically published,
#'   and after manifest/output finalization. Errors propagate without deleting
#'   validated state; callbacks should be idempotent. No callback is made for
#'   unvalidated data or merely reused batches.
#' @details Download batches and completion checksums are retained beside
#'   `file` in a `.ncbi` directory. The output is assembled locally and
#'   published only after every batch is validated; sequence XML supplies
#'   accession versions and declared lengths, so truncated sequence data are
#'   rejected. Resume uses frozen versions even if the live search has
#'   changed and requires the same `batch_size`. Allow local temporary disk
#'   space for the entire FASTA; no output or manifest is ever opened in
#'   append mode.
#'
#'   Progress lists have `phase` (`"manifest"` or `"download"`), `complete`
#'   (whether this public operation finished), `manifest_ready`, `index` and
#'   `batches` (1-based batch frontier and phase batch total), `count` (records
#'   in the current batch, zero for finalization), `completed` and `total`
#'   (records in this phase), `elapsed` seconds, `reason` (`"batch"`,
#'   `"complete"` or `"time_limit"`), and `freeze_id`/`dataset_id` identities.
#'   `paths` contains absolute `file`, `manifest`, `manifest_data` (the `.d`
#'   directory), `state`, `batch`, `receipt`, and `progress` RDS paths;
#'   inapplicable paths are `NULL`. The progress RDS is saved before the
#'   callback is invoked.
#' @return On completion, the number of records in `file`, invisibly (including
#'   when bounded options are used). On a time-limit pause, an invisible
#'   `ncbi_retrieval_progress` list as described above, with `complete = FALSE`.
#'   A partial FASTA is never published.
#' @seealso [build_reference_db()]
#' @examples
#' \donttest{
#' if (requireNamespace("rentrez", quietly = TRUE)) {
#'   out <- tempfile(fileext = ".fasta")
#'   try(download_ncbi_sequences("Malus[Organism] AND ITS2", out, max_records = 20))
#' }
#' }
#' @export
download_ncbi_sequences <- function(term, file, batch_size = 500, max_records = Inf,
                                    resume = FALSE, api_key = Sys.getenv("ENTREZ_KEY"),
                                    verbose = TRUE,
                                    manifest = paste0(file, ".manifest.rds"),
                                    retries = 4L, time_limit = Inf,
                                    checkpoint = NULL) {
  need_pkg("rentrez", "download sequences from NCBI")
  need_pkg("xml2", "validate NCBI sequence downloads")
  .ncbi_scalar_string(file, "file")
  .ncbi_arguments(term, manifest, max_records, api_key, retries)
  .ncbi_integer(batch_size, "batch_size", 1, 10000)
  check_flag(resume, "resume")
  check_flag(verbose, "verbose")
  control <- .ncbi_control(time_limit, checkpoint)
  file <- .ncbi_path(file)
  manifest <- .ncbi_path(manifest)
  .ncbi_check_paths(file, manifest)
  if (!resume && (file.exists(file) || dir.exists(paste0(file, ".ncbi")))) {
    stop("The file ", file, " or its batch state already exists. ",
         "Use resume = TRUE to continue a download, or choose another file name.",
         call. = FALSE)
  }
  if (resume && file.exists(file) &&
      !file.exists(file.path(paste0(file, ".ncbi"), "state.rds"))) {
    stop("Cannot resume a FASTA without manifest-bound batch state; ",
         "record counts alone are not safe. Choose a new output.", call. = FALSE)
  }
  frozen <- .ncbi_freeze_manifest(term, manifest, 10000, max_records,
                                  api_key, verbose, retries, control, file)
  if (inherits(frozen, "ncbi_retrieval_progress")) return(invisible(frozen))
  m <- .ncbi_read_state(manifest)
  .ncbi_download_manifest(m, manifest, file, batch_size, resume, api_key,
                           verbose, retries, control)
}

count_fasta_records <- function(file) {
  n <- 0
  con <- file(file, "r")
  on.exit(close(con))
  repeat {
    l <- readLines(con, n = 100000L, warn = FALSE)
    if (length(l) == 0L) break
    n <- n + sum(startsWith(l, ">"))
  }
  n
}

#' Build a reference (or contaminant) database from NCBI
#'
#' A one-step replacement for the shell commands previously needed to build
#' metacleaner databases: downloads all NCBI Nucleotide records that match
#' `term`, simplifies the headers to accessions, removes empty and
#' (optionally) duplicate sequences and writes one sequence per line.
#'
#' @inheritParams download_ncbi_sequences
#' @param file Output FASTA file for the finished database.
#' @param dereplicate Remove duplicate sequences (see [dereplicate()])?
#'   Default `FALSE`. Recommended for contaminant databases; **not**
#'   recommended for the reference database, because identical sequences from
#'   different genera are what reveals ambiguous or mislabeled entries.
#' @param min_length Remove sequences shorter than this. Default 0.
#' @param keep_download Keep the raw download next to `file` (with suffix
#'   `.raw.fasta`)? Default `FALSE`.
#' @param manifest Frozen manifest path, or `NULL` (default) to place it beside
#'   the raw FASTA. Raw batch state and the manifest are retained even when
#'   `keep_download = FALSE`, allowing reuse without a new search.
#' @return The path to `file`, invisibly.
#' @examples
#' \dontrun{
#' # Plant ITS1/ITS2 reference database (as used by Crone et al. 2023)
#' build_reference_db(
#'   '((((ITS1) OR 5.8S) OR 28S) OR ITS2) AND Embryophyta[Organism] AND ("0"[SLEN] : "10000"[SLEN])',
#'   "ITS_plants.fasta")
#' # Non-plant (contaminant) database
#' build_reference_db(
#'   '((((ITS1) OR 5.8S) OR 28S) OR ITS2) NOT Embryophyta[Organism] AND ("0"[SLEN] : "10000"[SLEN])',
#'   "ITS_nonplants.fasta", dereplicate = TRUE)
#' }
#' @export
build_reference_db <- function(term, file, dereplicate = FALSE, min_length = 0,
                               max_records = Inf, keep_download = FALSE,
                               api_key = Sys.getenv("ENTREZ_KEY"), verbose = TRUE,
                               manifest = NULL, resume = TRUE, batch_size = 500,
                               retries = 4L) {
  check_flag(dereplicate, "dereplicate")
  check_flag(keep_download, "keep_download")
  check_flag(resume, "resume")
  check_number(min_length, "min_length", 0)
  .ncbi_scalar_string(file, "file")
  raw_file <- paste0(sub("\\.(fa|fasta|fna|fas)$", "", file), ".raw.fasta")
  if (is.null(manifest)) manifest <- paste0(raw_file, ".manifest.rds")
  .ncbi_scalar_string(manifest, "manifest")
  .ncbi_check_paths(.ncbi_path(file), .ncbi_path(manifest))
  download_ncbi_sequences(term, raw_file, max_records = max_records,
                          resume = resume, api_key = api_key, verbose = verbose,
                          manifest = manifest, batch_size = batch_size, retries = retries)
  seqs <- read_fasta(raw_file)
  n0 <- length(seqs)
  seqs <- seqs[!duplicated(names(seqs))]
  seqs <- seqs[nchar(seqs) >= min_length]
  if (length(seqs) == 0) {
    stop("None of the ", n0, " downloaded sequences is at least ", min_length,
         " bases long, so nothing was written. Lower min_length or check the search term. ",
         "The download was kept in ", raw_file, ".", call. = FALSE)
  }
  if (dereplicate) seqs <- dereplicate(seqs)
  write_fasta(seqs, file)
  if (!keep_download) unlink(raw_file)
  msg(verbose, sprintf("Wrote %d of %d downloaded sequences to %s", length(seqs), n0, file))
  invisible(file)
}
