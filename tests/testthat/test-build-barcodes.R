bb_tax <- function(ids, taxid = rep("1", length(ids)),
                   genus = rep("Malus", length(ids)),
                   species = rep("Malus domestica", length(ids))) {
  data.frame(id = ids, taxid = taxid, genus = genus, species = species,
             stringsAsFactors = FALSE)
}

bb_raw <- function(insert) paste0("ACCGTA", insert, "AGCTTA")

bb_build <- function(x, taxonomy = bb_tax(names(x)), ...) {
  build_barcode_db(x = x, taxonomy = taxonomy, forward = "ACCGTA",
                   reverse = "TAAGCT", extraction_args = list(max_mismatches = 0),
                   verbose = FALSE, ...)
}

bb_with_namespace_bindings <- function(bindings, code) {
  ns <- asNamespace("metacleaner")
  old <- mget(names(bindings), envir = ns, inherits = FALSE)
  locked <- vapply(names(bindings), bindingIsLocked, logical(1), env = ns)
  replace <- function(values) {
    for (name in names(values)) {
      if (bindingIsLocked(name, ns)) unlockBinding(name, ns)
      assign(name, values[[name]], envir = ns)
      if (locked[[name]]) lockBinding(name, ns)
    }
  }
  # Own the exit stack: a later test-level on.exit(add = FALSE) must not
  # replace namespace restoration. force() also restores when the code errors.
  on.exit(replace(old), add = TRUE)
  replace(bindings)
  force(code)
}

test_that("builder namespace mocks restore bindings and locks on success and error", {
  ns <- asNamespace("metacleaner")
  nms <- c("download_ncbi_sequences", "extract_barcodes")
  original <- mget(nms, envir = ns, inherits = FALSE)
  locked <- vapply(nms, bindingIsLocked, logical(1), env = ns)
  mock <- function(...) NULL
  bindings <- stats::setNames(rep(list(mock), length(nms)), nms)
  expect_identical(bb_with_namespace_bindings(bindings, {
    expect_identical(mget(nms, envir = ns, inherits = FALSE), bindings)
    "scoped result"
  }), "scoped result")
  expect_identical(mget(nms, envir = ns, inherits = FALSE), original)
  expect_identical(vapply(nms, bindingIsLocked, logical(1), env = ns), locked)
  expect_error(bb_with_namespace_bindings(bindings, {
    expect_identical(mget(nms, envir = ns, inherits = FALSE), bindings)
    stop("mock scope aborted")
  }), "mock scope aborted")
  expect_identical(mget(nms, envir = ns, inherits = FALSE), original)
  expect_identical(vapply(nms, bindingIsLocked, logical(1), env = ns), locked)
})

test_that("builder extracts, cleans, dereplicates and writes complete offline outputs", {
  x <- c(z = bb_raw("CAGGTTACGATCACGT"), a = bb_raw("CAGGTTACGATCACGT"),
         failed = "TTTTTTTTTTTTTTTT")
  out <- tempfile("barcode output ")
  on.exit(unlink(out, recursive = TRUE))
  z <- bb_build(x, outdir = out, write_extraction_failures = TRUE)
  expect_equal(z$sequences, c(a = "CAGGTTACGATCACGT"))
  expect_identical(z$clean, z$sequences)
  expect_identical(z$taxonomy$id, "a")
  expect_identical(z$taxonomy$taxid, "1")
  expect_true(all(is.na(z$taxonomy$family)))
  expect_equal(nrow(z$audit), 3)
  expect_identical(z$audit$accession, names(x))
  expect_identical(z$audit$reason, c("exact", "kept", "no_primer_pair"))
  expect_identical(z$map$representative, c("a", "a", NA_character_))
  expect_length(z$quarantine, 0)
  expect_equal(z$extraction_failures, x["failed"])
  expect_true(all(file.exists(z$files)))
  expect_length(readLines(z$files[["quarantine"]]), 0)
  expect_identical(.extract_read_fasta(z$files[["extraction_failures"]]), x["failed"])
  saved <- utils::read.delim(z$files[["audit"]], stringsAsFactors = FALSE)
  expect_identical(saved$reason, z$audit$reason)
  expect_true(all(c("taxid", taxonomic_ranks()) %in% names(saved)))
  expect_error(bb_build(x, outdir = out), "already exist")
  expect_no_error(bb_build(x, outdir = out, overwrite = TRUE))
})

test_that("paired markers retain exact accession provenance and self exclusion", {
  # Identical products across markers must not merge across markers.
  f <- c(ITS1 = "ACCGTA", ITS2 = "GGCATC")
  r <- c(ITS1 = "TAAGCT", ITS2 = "TTCGAC")
  insert <- "CAGGTTACGATCACGT"
  raw <- paste0(f[1], insert, "AGCTTA", "TTTTTT", f[2], insert, "GTCGAA")
  x <- stats::setNames(raw, "AB123456.7")
  build <- function(...) build_barcode_db(
    x, taxonomy = bb_tax(names(x), taxid = "123"), forward = f, reverse = r,
    extraction_args = list(max_mismatches = 0), verbose = FALSE, ...)
  z <- build()
  ids <- c("AB123456.7|ITS1", "AB123456.7|ITS2")
  expect_identical(names(z$sequences), ids)
  expect_equal(unname(z$sequences), rep(insert, 2))
  expect_identical(z$taxonomy$id, ids)
  expect_identical(z$taxonomy$taxid, rep("123", 2))
  expect_identical(z$audit$accession, rep(names(x), 2))
  expect_identical(z$map$representative, ids)
  expect_identical(z$cleaning$ITS1$status$id, ids[1])
  expect_identical(z$cleaning$ITS1$status$top_hit, names(x))
  expect_identical(z$cleaning$ITS2$hits$reference$query, ids[2])
  expect_identical(z$cleaning$ITS2$hits$reference$subject, names(x))
  excluded <- build(exclude_self = TRUE, rescue = FALSE)
  expect_length(excluded$sequences, 0)
  expect_length(excluded$quarantine, 2)
  expect_true(all(excluded$audit$reason == "no match in reference database"))
})

test_that("literal pipes are never reparsed and generated IDs map to raw taxonomy", {
  x <- stats::setNames(bb_raw("CAGGTTACGATCACGT"), "raw|accession.1")
  f <- tempfile(fileext = ".fasta")
  on.exit(unlink(f))
  write_fasta(x, f)
  z <- bb_build(f, taxonomy = bb_tax(names(x), taxid = "77"))
  expect_identical(names(z$sequences), names(x))
  expect_identical(z$taxonomy$taxid, "77")
  z <- build_barcode_db(x, taxonomy = bb_tax(names(x), taxid = "77"),
                        forward = c(ITS1 = "ACCGTA", ITS2 = "GGCATC"),
                        reverse = c(ITS1 = "TAAGCT", ITS2 = "TTCGAC"),
                        extraction_args = list(max_mismatches = 0), verbose = FALSE)
  expect_identical(names(z$sequences), "raw|accession.1|ITS1")
  expect_identical(z$taxonomy$taxid, "77")
  expect_identical(z$audit$accession, rep(names(x), 2))
})

test_that("contaminant matching wins even when the contaminant shares the genus", {
  insert <- "CAGGTTACGATCACGT"
  x <- c(a = bb_raw(insert), b = bb_raw("TTCACGAGTCCGATAC"),
         failed = "TTTT")
  tax <- bb_tax(c(names(x), "fungus"))
  z <- bb_build(x, taxonomy = tax, contaminants = c(fungus = insert))
  expect_identical(names(z$sequences), "b")
  expect_identical(names(z$quarantine), "a")
  expect_identical(unname(z$quarantine), insert)
  expect_identical(z$audit$reason[1], "matches contaminant database")
  expect_identical(z$audit$taxid[1], "1")
  expect_identical(z$map$representative, c(NA_character_, "b", NA_character_))
  expect_identical(names(z$extraction_failures), "failed")
})

test_that("cross-taxonomic duplicates remain visible until after cleaning", {
  x <- c(a = bb_raw("CAGGTTACGATCACGT"), b = bb_raw("CAGGTTACGATCACGT"))
  tax <- bb_tax(names(x), c("1", "2"), c("Malus", "Pyrus"),
                c("Malus domestica", "Pyrus communis"))
  z <- bb_build(x, taxonomy = tax)
  expect_length(z$sequences, 0)
  expect_length(z$quarantine, 2)
  expect_true(all(z$audit$reason == "matches multiple genus"))
  expect_identical(z$cleaning$barcode$settings$n_reference, 2L)
  expect_identical(z$audit$taxid, c("1", "2"))
  expect_true(all(is.na(z$map$representative)))
})

test_that("post-cleaning duplicates respect taxid and unresolved species", {
  x <- c(a = bb_raw("CAGGTTACGATCACGT"), b = bb_raw("CAGGTTACGATCACGT"),
         unknown = bb_raw("CAGGTTACGATCACGT"))
  tax <- bb_tax(names(x), taxid = c("1", "2", NA_character_),
                species = c("Malus domestica", "Malus sieversii", NA_character_))
  z <- bb_build(x, taxonomy = tax)
  expect_identical(names(z$sequences), names(x))
  expect_identical(z$taxonomy$taxid, tax$taxid)
  expect_identical(z$taxonomy$species, tax$species)
  expect_true(all(is.na(z$taxonomy$order)))
  expect_identical(z$map$representative, names(x))
  expect_equal(z$dereplication$barcode$summary$unresolved, 1)
  z <- bb_build(x, dereplicate = FALSE)
  expect_identical(names(z$sequences), names(x))
})

test_that("unknown query taxonomy is audited, not invented", {
  x <- c(unknown = bb_raw("CAGGTTACGATCACGT"))
  z <- bb_build(x, taxonomy = bb_tax("unrelated"))
  expect_length(z$sequences, 0)
  expect_length(z$quarantine, 1)
  expect_identical(z$audit$reason, "no taxonomy for query at genus")
  expect_true(all(is.na(z$audit[, c("taxid", taxonomic_ranks())])))
})

test_that("zero extraction writes empty FASTAs and every original failure reason", {
  x <- c(a = "TTTT", empty = "", missing = NA_character_)
  out <- tempfile()
  on.exit(unlink(out, recursive = TRUE))
  z <- bb_build(x, outdir = out, write_extraction_failures = TRUE)
  expect_length(z$sequences, 0)
  expect_length(z$quarantine, 0)
  expect_equal(nrow(z$taxonomy), 0)
  expect_identical(names(z$taxonomy), c("id", "taxid", taxonomic_ranks()))
  expect_equal(nrow(z$audit), 3)
  expect_identical(z$audit$reason, c("no_primer_pair", "invalid_dna", "invalid_dna"))
  expect_true(all(is.na(z$map$representative)))
  expect_identical(z$extraction_failures, x)
  expect_length(readLines(z$files[["fasta"]]), 0)
  expect_length(readLines(z$files[["extracted"]]), 0)
  expect_length(readLines(z$files[["quarantine"]]), 0)
  saved <- .extract_read_fasta(z$files[["extraction_failures"]])
  expect_identical(saved, c(a = "TTTT", empty = "", missing = ""))
})

test_that("ambiguous extraction evidence creates only one audit and mapping row", {
  x <- c(a = paste0(bb_raw("CAGGTTACGATCACGT"), "TTTT",
                     bb_raw("TTCACGAGTCCGATAC")))
  z <- bb_build(x)
  expect_equal(nrow(z$extraction$coordinates), 2)
  expect_equal(nrow(z$audit), 1)
  expect_equal(nrow(z$map), 1)
  expect_identical(z$audit$reason, "multiple_primer_pairs")
  expect_identical(z$extraction_failures, x)
  expect_length(z$sequences, 0)
})

test_that("all-cleaning-flagged outputs remain well formed and quarantine is saved", {
  x <- c(a = bb_raw("CAGGTTACGATCACGT"), b = bb_raw("CAGGTTACGATCACGT"))
  out <- tempfile()
  on.exit(unlink(out, recursive = TRUE))
  z <- bb_build(x, contaminants = c(con = "CAGGTTACGATCACGT"), outdir = out)
  expect_identical(z$taxonomy$id, character())
  expect_identical(names(z$sequences), character())
  expect_length(z$extraction_failures, 0)
  expect_identical(names(z$quarantine), names(x))
  expect_identical(.extract_read_fasta(z$files[["quarantine"]]), z$quarantine)
  expect_length(readLines(z$files[["fasta"]]), 0)
  expect_equal(nrow(utils::read.delim(z$files[["taxonomy"]])), 0)
  expect_false("extraction_failures" %in% names(z$files))
})

test_that("empty named vectors and empty FASTAs return well-formed saved results", {
  f <- tempfile(fileext = ".fa")
  out <- tempfile()
  on.exit(unlink(c(f, out), recursive = TRUE))
  writeLines(character(), f)
  for (x in list(character(), f)) {
    z <- bb_build(x, taxonomy = bb_tax(character()), outdir = out, overwrite = TRUE)
    expect_length(z$sequences, 0)
    expect_length(z$quarantine, 0)
    expect_equal(nrow(z$audit), 0)
    expect_equal(nrow(z$map), 0)
    expect_equal(nrow(z$taxonomy), 0)
    expect_true(all(file.exists(z$files)))
    expect_length(readLines(z$files[["fasta"]]), 0)
    expect_equal(nrow(utils::read.delim(z$files[["audit"]])), 0)
    expect_equal(nrow(z$cleaning$barcode$status), 0)
  }
})

test_that("empty multi-marker builds preserve marker-specific result schemas", {
  z <- build_barcode_db(
    character(), taxonomy = bb_tax(character()),
    forward = c(ITS1 = "ACCGTA", ITS2 = "GGCATC"),
    reverse = c(ITS1 = "TAAGCT", ITS2 = "TTCGAC"), verbose = FALSE)
  expect_identical(names(z$cleaning), c("ITS1", "ITS2"))
  expect_identical(names(z$dereplication), c("ITS1", "ITS2"))
  expect_equal(nrow(z$taxonomy), 0)
  expect_equal(nrow(z$map), 0)
  expect_equal(nrow(z$cleaning$ITS2$status), 0)
  expect_equal(nrow(z$dereplication$ITS1$map), 0)
})

test_that("gzip FASTA and local taxonomy source fallback retain biological taxids", {
  x <- c(a = bb_raw("CAGGTTACGATCACGT"), b = bb_raw("TTCACGAGTCCGATAC"))
  f <- tempfile(fileext = ".fasta.gz")
  tf <- tempfile(fileext = ".tax")
  on.exit(unlink(c(f, tf)))
  write_fasta(x, f)
  writeLines('1,"a",1,"Eukaryota",NA,NA,NA,NA,"Malus","Malus domestica"', tf)
  z <- bb_build(f, taxonomy = list(tf, bb_tax("b", taxid = "2")))
  expect_identical(names(z$sequences), names(x))
  expect_identical(z$taxonomy$taxid, c("1", "2"))
  expect_true(all(is.na(z$taxonomy$family)))
})

test_that("containment is applied only after cleaning and maps directly to final IDs", {
  x <- c(a = bb_raw("CAGGTTACGATCACGT"), b = bb_raw("CAGGTTACGATCAC"),
         c = bb_raw("CAGGTTACGATC"))
  z <- bb_build(x, containment = TRUE, derep_args = list(seed_length = 4))
  expect_identical(names(z$sequences), "a")
  expect_identical(z$map$representative, rep("a", 3))
  expect_identical(z$audit$reason, c("kept", "containment", "containment"))
  expect_equal(nrow(z$cleaning$barcode$status), 3)
})

test_that("explicit empty references and empty contaminants are supported", {
  x <- c(a = bb_raw("CAGGTTACGATCACGT"))
  z <- bb_build(x, reference = character(), contaminants = character())
  expect_length(z$sequences, 0)
  expect_identical(z$audit$reason, "no match in reference database")
  z <- bb_build(x, reference = character(), contaminants = c(con = "CAGGTTACGATCACGT"))
  expect_identical(z$audit$reason, "matches contaminant database")
})

test_that("marker-wise reference and contaminant databases are supported", {
  x <- c(a = "ACCGTACAGGTTACGATCACGTAGCTTATTTTTTGGCATCTTCACGAGTCCGATACGTCGAA")
  z <- build_barcode_db(
    x, taxonomy = bb_tax(c("a", "r1", "r2")), forward = c(one = "ACCGTA", two = "GGCATC"),
    reverse = c(one = "TAAGCT", two = "TTCGAC"),
    reference = list(one = c(r1 = "CAGGTTACGATCACGT"), two = c(r2 = "TTCACGAGTCCGATAC")),
    contaminants = list(one = NULL, two = c(con = "TTCACGAGTCCGATAC")),
    extraction_args = list(max_mismatches = 0), verbose = FALSE)
  expect_identical(names(z$sequences), "a|one")
  expect_identical(names(z$quarantine), "a|two")
  expect_identical(z$audit$reason, c("kept", "matches contaminant database"))
})

test_that("download-to-builder integration is mocked and preserves download arguments", {
  raw <- c(a = bb_raw("CAGGTTACGATCACGT"))
  calls <- NULL
  fake_download <- function(
    term, file, verbose, max_records = Inf, resume = FALSE, ...) {
    calls <<- list(term = term, file = file, max_records = max_records, resume = resume)
    write_fasta(raw, file)
    invisible(length(raw))
  }
  out <- tempfile()
  on.exit(unlink(out, recursive = TRUE))
  z <- bb_with_namespace_bindings(list(download_ncbi_sequences = fake_download),
    build_barcode_db(term = "OFFLINE MOCK ONLY", taxonomy = bb_tax("a"),
                     forward = "ACCGTA", reverse = "TAAGCT", outdir = out,
                     download_args = list(max_records = 1, resume = TRUE),
                     extraction_args = list(max_mismatches = 0), verbose = FALSE))
  expect_identical(calls$term, "OFFLINE MOCK ONLY")
  expect_identical(calls$max_records, 1)
  expect_true(calls$resume)
  expect_identical(names(z$sequences), "a")
  expect_true(file.exists(z$settings$download_file))
})

test_that("rescue stays explicit and defaults do not assert independent validation", {
  x <- c(a = bb_raw("CAGGTTACGATCACGTCAGGTTACGATCACGT"))
  ref <- c(r = "CAGGTTACGATCACGTCAGGTTACGATCACGA")
  tax <- bb_tax(c("a", "r"))
  z <- bb_build(x, taxonomy = tax, reference = ref)
  strict <- bb_build(x, taxonomy = tax, reference = ref, rescue = FALSE)
  expect_true(z$settings$rescue)
  expect_false(z$settings$independent_validation)
  expect_identical(names(z$sequences), "a")
  expect_length(strict$sequences, 0)
  expect_false(strict$settings$rescue)
  expect_true(bb_build(x)$settings$reference_is_raw_input)
})

test_that("profile extraction settings are passed through without primer assumptions", {
  seen <- NULL
  fake_extract <- function(
    x, forward, reverse, method, marker, seeds, iterations) {
    seen <<- list(method = method, seeds = seeds, iterations = iterations)
    co <- .extract_row(names(x), marker, "hmm", reason = "")
    co$start <- 1L
    co$end <- 16L
    co$strand <- "+"
    co$status <- "extracted"
    co$output_id <- names(x)
    list(sequences = stats::setNames(substr(x, 1, 16), names(x)), coordinates = co,
         flagged = co[FALSE, ], diagnostics = list())
  }
  x <- c(a = "CAGGTTACGATCACGT")
  seeds <- c(seed = "CAGGTTACGATCACGT")
  z <- bb_with_namespace_bindings(list(extract_barcodes = fake_extract),
    build_barcode_db(x, taxonomy = bb_tax("a"), method = "hmm", marker = "ITS2",
                     extraction_args = list(seeds = seeds, iterations = 1L),
                     verbose = FALSE))
  expect_identical(z$sequences, x)
  expect_identical(seen, list(method = "hmm", seeds = seeds, iterations = 1L))
  expect_identical(z$extraction$coordinates$support, "hmm")
})

test_that("invalid builder inputs fail before work and option collisions are rejected", {
  x <- c(a = bb_raw("CAGGTTACGATCACGT"))
  expect_error(build_barcode_db(taxonomy = bb_tax("a")), "exactly one")
  expect_error(build_barcode_db(x, term = "NO NETWORK", taxonomy = bb_tax("a")), "exactly one")
  expect_error(build_barcode_db(x), "taxonomy")
  expect_error(build_barcode_db(term = "NO NETWORK", taxonomy = bb_tax("a")),
               "download_file")
  expect_error(bb_build(c(a = "ACGT", a = "ACGT")), "unique nonempty")
  expect_error(bb_build(stats::setNames("ACGT", "has space")), "FASTA-token")
  expect_error(bb_build(x, prefix = "../unsafe"), "basename")
  expect_error(build_barcode_db(x, taxonomy = bb_tax("a"), extraction_args = list(x = x)),
               "additional options")
  expect_error(bb_build(x, derep_args = list(rank = "genus")), "additional options")
  expect_error(bb_build(x, download_args = list(file = tempfile())), "additional options")
  expect_error(bb_build(x, reference = list(wrong = x)), "one named entry")
  expect_error(build_barcode_db(character(), taxonomy = bb_tax(character()),
                                forward = "AC", reverse = "GTA"), "primers")
  expect_error(build_barcode_db(character(), taxonomy = bb_tax(character()),
                                forward = "ACG", reverse = "GTA",
                                extraction_args = list(min_length = 0)), "min_length")
})
