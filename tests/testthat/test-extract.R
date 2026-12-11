test_that("primer extraction removes primers and maps both original strands", {
  plus <- "TTACCGTACAGGAGCTTAATGG"
  x <- c(plus = plus, minus = .extract_rc(plus))
  z <- extract_barcodes(x, "ACCGTA", "TAAGCT", max_mismatches = 0)
  expect_equal(z$sequences, c(plus = "CAGG", minus = "CAGG"))
  expect_equal(z$coordinates$start, c(9, 11))
  expect_equal(z$coordinates$end, c(12, 14))
  expect_equal(z$coordinates$strand, c("+", "-"))
  expect_equal(z$coordinates$forward_mismatches, c(0, 0))
  expect_equal(z$coordinates$reverse_mismatches, c(0, 0))
  expect_true(all(z$coordinates$support == "primers"))
  expect_equal(nrow(z$flagged), 0)
})

test_that("primer IUPAC matching is conservative about reference ambiguity", {
  z <- extract_barcodes(c(a = "TTACCGTACAGGAGCTTAATGG"), "ACCRTA", "TAAGCT",
                        max_mismatches = 0)
  expect_equal(z$sequences, c(a = "CAGG"))
  # Ambiguous reference bases are mismatches, even against primer N or R.
  h <- .extract_primer_hits("NCCGTA", "NCCGTA", 2)
  expect_equal(h$mismatches, 1)
  expect_equal(nrow(.extract_primer_hits("NCCGTA", "NCCGTA", 0)), 0)
  expect_equal(nrow(.extract_primer_hits("ACCRTA", "ACCRTA", 0)), 0)
  expect_equal(nrow(.extract_primer_hits("NNNGTA", "NNNGTA", 2)), 0)
  nref <- extract_barcodes(c(a = "TTNCCGTACAGGAGCTTAATGG"), "ACCGTA", "TAAGCT")
  expect_equal(nref$coordinates$forward_mismatches, 1)
  expect_equal(length(extract_barcodes(c(a = "TTNCCGTACAGGAGCTTAATGG"),
                                      "ACCGTA", "TAAGCT",
                                      max_mismatches = 0)$sequences), 0)
})

test_that("substitution budgets are per primer and both 3-prime ends are exact", {
  expect_equal(.extract_primer_hits("TTCGTA", "ACCGTA", 2)$mismatches, 2)
  expect_equal(nrow(.extract_primer_hits("TGAGTA", "ACCGTA", 2)), 0)
  expect_equal(nrow(.extract_primer_hits("ACCGTT", "ACCGTA", 2)), 0)
  expect_equal(nrow(.extract_primer_hits("ACCGTN", "ACCGTA", 2)), 0)
  # Reverse-binding 3-prime end is the LEFT end of reverse-complement primer.
  expect_equal(nrow(.extract_primer_hits("TGCTTA", "AGCTTA", 2, TRUE)), 0)
  expect_equal(.extract_primer_hits("AGCTTG", "AGCTTA", 2, TRUE)$mismatches, 1)
  expect_equal(nrow(.extract_primer_hits("ACCGGTA", "ACCGTA", 0)), 0)
  z <- extract_barcodes(c(a = "TTCGTACAGGAGCTTG"), "ACCGTA", "TAAGCT")
  expect_equal(z$sequences, c(a = "CAGG"))
  expect_equal(z$coordinates$forward_mismatches, 2)
  expect_equal(z$coordinates$reverse_mismatches, 1)
})

test_that("pairing uses reverse complement and does not select among repeats", {
  # The synthesized reverse primer itself is not its forward-strand binding site.
  wrong <- extract_barcodes(c(a = "ACCGTACAGGTAAGCT"), "ACCGTA", "TAAGCT",
                            max_mismatches = 0)
  expect_length(wrong$sequences, 0)
  repeat_seq <- c(a = "ACCGTACAGGAGCTTAATAGCTTA")
  z <- extract_barcodes(repeat_seq, "ACCGTA", "TAAGCT", max_mismatches = 0,
                        max_length = 5)
  expect_length(z$sequences, 0)
  expect_equal(nrow(z$flagged), 2)
  expect_true(all(z$flagged$reason == "multiple_primer_pairs"))
  expect_true(all(is.na(z$flagged$output_id)))
  # Inverted ordering cannot be used as a primer pair.
  bad_order <- extract_barcodes(c(a = "AGCTTACAGGACCGTA"), "ACCGTA", "TAAGCT",
                                max_mismatches = 0)
  expect_length(bad_order$sequences, 0)
})

test_that("length bounds are optional and no fixed barcode length is assumed", {
  for (insert in c("C", strrep("C", 400))) {
    x <- c(a = paste0("ACCGTA", insert, "AGCTTA"))
    z <- extract_barcodes(x, "ACCGTA", "TAAGCT", max_mismatches = 0)
    expect_equal(z$sequences, stats::setNames(insert, "a"))
    expect_equal(z$coordinates$start, 7)
    expect_equal(z$coordinates$end, 6 + nchar(insert))
  }
  z <- extract_barcodes(c(a = "ACCGTACAGGAGCTTA"), "ACCGTA", "TAAGCT",
                        min_length = 5, max_mismatches = 0)
  expect_equal(z$flagged$reason, "length_out_of_range")
  expect_error(extract_barcodes(c(a = "ACGT"), "ACG", "TAC",
                                min_length = 0), "min_length")
  expect_error(extract_barcodes(c(a = "ACGT"), "ACG", "TAC",
                                max_mismatches = 1.5), "max_mismatches")
})

test_that("invalid DNA is flagged per input rather than silently discarded", {
  x <- c(good = "ACCGTACAGGAGCTTA", empty = "", rna = "ACGU",
         gap = "AC-GT", missing = NA_character_, whitespace = "AC GT")
  z <- extract_barcodes(x, "ACCGTA", "TAAGCT", max_mismatches = 0)
  expect_equal(z$sequences, c(good = "CAGG"))
  expect_equal(z$coordinates$accession, names(x))
  expect_equal(z$flagged$accession, names(x)[-1])
  expect_true(all(z$flagged$reason == "invalid_dna"))
  expect_error(extract_barcodes(c(a = "ACGT", a = "ACGT"), "ACG", "TAC"),
               "unique nonempty")
  expect_error(extract_barcodes(c(a = "ACGT"), "ACU", "TAC"), "DNA primers")
})

test_that("FASTA input preserves the coordinate audit including empty entries", {
  f <- tempfile(fileext = ".fa")
  on.exit(unlink(f))
  writeLines(c(">a full header", "ttaccgta", "caggagcttaatgg", ">empty",
               ">bad", "AC-GT"), f)
  z <- extract_barcodes(f, "ACCGTA", "TAAGCT", max_mismatches = 0)
  expect_equal(z$sequences, c(a = "CAGG"))
  expect_equal(z$coordinates$accession, c("a", "empty", "bad"))
  expect_equal(z$coordinates$start[1], 9)
  expect_equal(z$flagged$reason, rep("invalid_dna", 2))
  writeLines(c(">a", "ACGT", ">a", "ACGT"), f)
  expect_error(extract_barcodes(f, "ACG", "TAC"), "unique nonempty")
})

test_that("user-supplied PCR1 primers and marker pairs are used verbatim", {
  f <- c(ITS1 = "AGCCATGAA", ITS2 = "ACCGTA")
  r <- c(ITS1 = "TCGAGTGCC", ITS2 = "TAAGCT")
  x <- c(a = paste0(f[1], "CGTA", .extract_rc(r[1])))
  z <- extract_barcodes(x, f, r, max_mismatches = 0)
  expect_equal(z$sequences, c("a|ITS1" = "CGTA"))
  expect_equal(z$coordinates$marker, c("ITS1", "ITS2"))
  expect_equal(z$flagged$marker, "ITS2")
  expect_error(extract_barcodes(x, f, rev(r)), "identical marker order")
  expect_error(extract_barcodes(x, f, r, marker = "one"), "one marker")
})

test_that("nhmmer parsing uses profile LENG not target sequence length", {
  f <- tempfile()
  h <- tempfile()
  on.exit(unlink(c(f, h)))
  writeLines(c("HMMER3/f", "LENG  100", "//"), h)
  writeLines(c(
    "# target acc query acc hmmfrom hmmto alifrom alito envfrom envto sqlen strand E score bias",
    "seq1 - barcode - 1 100 151 250 145 253 1000 + 1e-8 80 0 description",
    "seq2 - barcode - 3 97 700 606 704 602 1000 - 2e-6 70.5 0 description"), f)
  z <- .extract_parse_nhmmer(f, .extract_model_length(h))
  expect_equal(z$model_coverage, c(1, .95))
  expect_equal(z$start, c(151, 606))
  expect_equal(z$end, c(250, 700))
  expect_equal(z$strand, c("+", "-"))
  expect_equal(z$score, c(80, 70.5))
  expect_equal(z$target_length, c(1000, 1000))
  writeLines("seq - query - 1 101 1 101 1 101 1000 + 1e-8 10 0", f)
  expect_error(.extract_parse_nhmmer(f, 100), "Malformed nhmmer")
  writeLines("LENG nope", h)
  expect_error(.extract_model_length(h), "LENG")
  writeLines("# no hits", f)
  expect_equal(nrow(.extract_parse_nhmmer(f, 100)), 0)
})

test_that("profile hit selection requires a unique best locus", {
  h <- data.frame(start = c(10, 10, 50), end = c(20, 20, 60),
                  strand = c("+", "+", "-"), model_coverage = c(1, 1, 1),
                  evalue = c(1e-8, 1e-8, 1e-8), score = c(50, 50, 49))
  b <- .extract_best_profile_hit(h, 1, .005, 1e-6)
  expect_equal(b$hit$start, 10)
  h$score[3] <- 50
  expect_equal(.extract_best_profile_hit(h, 1, .005, 1e-6)$reason,
               "ambiguous_profile_hits")
  h$model_coverage <- .5
  expect_equal(.extract_best_profile_hit(h, .98, .005, 1e-6)$reason,
               "no_qualifying_profile_hit")
  expect_lte(length(.extract_exemplars(c("A", "AC", "ACG", "ACGT"), 2)), 2)
})

test_that("mocked HMM extraction iterates, converges and bounds training", {
  alignment_sizes <- integer()
  searches <- 0L
  fake_run <- function(command, args, stdout, stderr) {
    args <- as.character(args)
    writeLines(character(), stderr)
    if (command == "mafft") {
      train <- .extract_read_fasta(tail(args, 1))
      alignment_sizes <<- c(alignment_sizes, length(train))
      writeLines(readLines(tail(args, 1)), stdout)
    } else if (command == "hmmbuild") {
      writeLines(c("HMMER3/f", "LENG 4", "//"), args[length(args) - 1L])
    } else if (command == "nhmmer") {
      searches <<- searches + 1L
      expect_equal(args[match("-E", args) + 1L], "0.005")
      target <- .extract_read_fasta(tail(args, 1))
      lines <- "# mocked nhmmer"
      if ("seq000000001" %in% names(target)) lines <- c(lines,
        "seq000000001 - barcode - 1 4 3 6 3 6 12 + 1e-8 20 0")
      if ("seq000000002" %in% names(target)) lines <- c(lines,
        "seq000000002 - barcode - 1 3 8 6 8 6 12 - 1e-8 19 0")
      writeLines(lines, args[match("--tblout", args) + 1L])
    } else stop("Unexpected mocked command")
    invisible(0L)
  }
  local_mocked_bindings(.extract_find_tool = function(x) x,
                        .extract_run_tool = fake_run, .package = "metacleaner")
  x <- c(a = "TTACGAAAAAAA", b = "GGGTTACGTCCC", c = "TTTTTTTTTTTT")
  z <- extract_barcodes(x, method = "hmm", seeds = c(seed = "ACGT"),
                        iterations = c(5L, 5L), coverage = c(1, .75),
                        max_exemplars = 2L)
  expect_equal(z$sequences, c(a = "ACGA", b = "CGT"))
  expect_equal(z$coordinates$start[1:2], c(3, 6))
  expect_equal(z$coordinates$end[1:2], c(6, 8))
  expect_equal(z$coordinates$strand[1:2], c("+", "-"))
  expect_true(all(z$coordinates$support == "hmm"))
  expect_true(all(is.na(z$coordinates$forward_mismatches)))
  expect_equal(z$flagged$accession, "c")
  expect_equal(z$flagged$reason, "no_profile_hit")
  expect_equal(z$diagnostics$iterations$newly_extracted, c(1, 0, 1, 0))
  expect_equal(searches, 4)
  expect_true(all(alignment_sizes <= 2))
  expect_true(2 %in% alignment_sizes)
})

test_that("optional methods reject primer confirmation and missing dependencies clearly", {
  x <- c(a = "ACGT")
  expect_error(extract_barcodes(x, "ACG", "TAC", method = "hmm"),
               "does not verify PCR")
  expect_error(extract_barcodes(x, method = "hmm"), "pretrimmed")
  expect_error(extract_barcodes(x, method = "hmm", seeds = x,
                                mafft = "__metacleaner_absent_executable__"),
               "Install it separately")
  expect_error(extract_barcodes(x, method = "itsx",
                                itsx = "__metacleaner_absent_executable__"),
               "No automatic installation")
  expect_error(extract_barcodes(x, method = "hmm", seeds = x,
                                coverage = 1, iterations = c(1, 2)), "equally sized")
})

test_that("tool failures include captured stderr and quote argument paths", {
  stdout <- tempfile("stdout with space ")
  stderr <- tempfile("stderr with space ")
  on.exit(unlink(c(stdout, stderr)))
  script <- file.path(R.home("bin"), "Rscript")
  expect_error(.extract_run_tool(script,
    c("-e", "cat('profile diagnostic', file=stderr()); quit(status=7L)"),
    stdout, stderr), "exit 7.*profile diagnostic")
})

test_that("ITSx positions are mapped from oriented to original coordinates", {
  p <- tempfile()
  d <- tempfile()
  on.exit(unlink(c(p, d)))
  writeLines(c(
    "seq1\t20 bp.\tSSU: 1-2\tITS1: 3-8\t5.8S: 9-12\tITS2: 13-17\tLSU: 18-20",
    "seq2\t20 bp.\tSSU: Not found\tITS1: Not found\t5.8S: 1-12\tITS2: 13-17\tLSU: 18-20"), p)
  writeLines(c("seq1\t20\tF\t1\t3", "seq2\t20\tF\t0\t3"), d)
  z <- .extract_parse_itsx(p, d, c("ITS1", "ITS2"))
  expect_equal(z$start, c(13, 4, 13))
  expect_equal(z$end, c(18, 8, 17))
  expect_equal(z$strand, c("-", "-", "+"))
  expect_equal(z$marker, c("ITS1", "ITS2", "ITS2"))
  expect_true(all(z$itsx_completeness == "complete"))
  expect_true(all(z$itsx_flanks_complete))
})

test_that("mocked ITSx preserves input IDs and does not imply PCR support", {
  fake_run <- function(command, args, stdout, stderr) {
    expect_equal(command, "ITSx")
    expect_equal(args[match("--complement", args) + 1L], "T")
    expect_equal(args[match("--only_full", args) + 1L], "T")
    prefix <- args[match("-o", args) + 1L]
    writeLines(paste0("seq000000001\t20 bp.\tSSU: 1-2\tITS1: 3-8",
                      "\t5.8S: 9-12\tITS2: 13-17\tLSU: 18-20"),
                paste0(prefix, ".positions.txt"))
    writeLines("seq000000001\t20\tF\t1\t3", paste0(prefix, ".extraction.results"))
    writeLines(c(">seq000000001", "TTAACC"), paste0(prefix, ".ITS1.fasta"))
    invisible(0L)
  }
  local_mocked_bindings(.extract_find_tool = function(x) x,
                        .extract_run_tool = fake_run, .package = "metacleaner")
  x <- stats::setNames("AACCGGTTAACCGGTTAACC", "id with spaces;*")
  z <- extract_barcodes(x, method = "itsx", marker = "ITS1")
  expect_equal(names(z$sequences), names(x))
  expect_equal(unname(z$sequences), .extract_rc(substr(x, 13, 18)))
  expect_equal(z$coordinates$start, 13)
  expect_equal(z$coordinates$end, 18)
  expect_equal(z$coordinates$support, "itsx")
  expect_true(is.na(z$coordinates$forward_mismatches))
  expect_equal(z$coordinates$itsx_completeness, "complete")
  expect_true(z$coordinates$itsx_fasta_present)
  expect_true(z$coordinates$itsx_fasta_match)
  expect_match(z$diagnostics$support, "not PCR confirmation")
})

# Minimal retained ITSx 1.1.3 output for pilot accession QB381917.1.
# The real run reported ITS2: 1-103 but omitted the ID from ITS2 FASTA.
test_that("real broken QB381917.1 positions never manufacture an ITS2 extraction", {
  x <- c("QB381917.1" = paste0(
    "GTCTTGGCAGCAGGTAGTCGATCAATCGGTGCCACCGCCACGTGCGTCGGGCACGCATCGGGACTCCGATA",
    "GACCCCAACGCGCCCGTCACGGGTGCCTCACAACGCGACCCCAGGTCAGGCGGGGCTACCCGCTGAG"))
  expect_equal(nchar(x[[1]]), 138)
  fake_run <- function(command, args, stdout, stderr) {
    prefix <- args[match("-o", args) + 1L]
    writeLines(paste0("seq000000001\t138 bp.\tSSU: Not found\tITS1: Not found",
      "\t5.8S: Not found\tITS2: 1-103\tLSU: 104-138",
      "\tBroken or partial sequence, no 5.8S! "), paste0(prefix, ".positions.txt"))
    writeLines(paste0("seq000000001\t138\tT\t0\t1\t1.4e-13\t42.5\t10.625",
      "\t1\t138\t4_LSU\t4_LSU\t\t4_LSU\tT: 1 1.4e-13 42.5"),
      paste0(prefix, ".extraction.results"))
    writeLines(paste0("seq000000001\tEnd of SSU sequence not found; ",
      "The 5.8S sequence was not found at all"), paste0(prefix, ".problematic.txt"))
    writeLines(character(), paste0(prefix, ".ITS2.fasta"))
  }
  local_mocked_bindings(.extract_find_tool = function(x) x,
                        .extract_run_tool = fake_run, .package = "metacleaner")
  for (allow in c(FALSE, TRUE)) {
    z <- extract_barcodes(x, method = "itsx", marker = "ITS2",
                          only_full = FALSE, allow_partial = allow)
    expect_length(z$sequences, 0)
    expect_equal(z$flagged$accession, "QB381917.1")
    expect_equal(z$flagged$reason, "itsx_region_not_emitted")
    expect_equal(z$flagged$start, 1)
    expect_equal(z$flagged$end, 103)
    expect_equal(z$flagged$itsx_completeness, "partial")
    expect_equal(z$flagged$itsx_left_flank, "Not found")
    expect_equal(z$flagged$itsx_annotation, "Broken or partial sequence, no 5.8S! ")
    expect_match(z$flagged$itsx_problem, "5.8S sequence was not found", fixed = TRUE)
    expect_false(z$flagged$itsx_fasta_present)
    expect_true(is.na(z$flagged$output_id))
  }
})

test_that("ITSx FASTA membership is exact, per input and per marker", {
  mode <- "single"
  fake_run <- function(command, args, stdout, stderr) {
    prefix <- args[match("-o", args) + 1L]
    ids <- sprintf("seq%09d", 1:2)
    writeLines(paste0(ids, "\t20 bp.\tSSU: 1-2\tITS1: 3-8",
                      "\t5.8S: 9-12\tITS2: 13-17\tLSU: 18-20"),
               paste0(prefix, ".positions.txt"))
    writeLines(paste0(ids, "\t20\tT\t0\t3"), paste0(prefix, ".extraction.results"))
    if (mode == "single") {
      writeLines(c(">seq000000002", "CCGGTT"), paste0(prefix, ".ITS1.fasta"))
    } else if (mode == "prefix") {
      writeLines(c(">seq000000002_extra", "CCGGTT"), paste0(prefix, ".ITS1.fasta"))
    } else if (mode == "duplicate") {
      writeLines(rep(c(">seq000000002", "CCGGTT"), 2), paste0(prefix, ".ITS1.fasta"))
    } # "absent" leaves both files absent, rather than empty.
  }
  local_mocked_bindings(.extract_find_tool = function(x) x,
                        .extract_run_tool = fake_run, .package = "metacleaner")
  x <- c(a = "AACCGGTTAACCGGTTAACC", b = "AACCGGTTAACCGGTTAACC")
  z <- extract_barcodes(x, method = "itsx")
  expect_identical(z$sequences, c("b|ITS1" = "CCGGTT"))
  expect_equal(z$coordinates$itsx_fasta_present, c(FALSE, FALSE, TRUE, FALSE))
  expect_true(all(z$flagged$reason == "itsx_region_not_emitted"))
  mode <- "absent"
  expect_length(extract_barcodes(x, method = "itsx")$sequences, 0)
  mode <- "duplicate"
  z <- extract_barcodes(x, method = "itsx")
  expect_length(z$sequences, 0)
  expect_equal(z$coordinates$reason[3], "ambiguous_itsx_fasta")
  mode <- "prefix"
  expect_error(extract_barcodes(x, method = "itsx"), "unknown input IDs")
})

test_that("ITSx requires exact oriented FASTA and explicitly opts in to partials", {
  partial <- FALSE
  warning <- ""
  wrong <- FALSE
  duplicated_positions <- FALSE
  fake_run <- function(command, args, stdout, stderr) {
    expect_equal(args[match("--only_full", args) + 1L], "F")
    prefix <- args[match("-o", args) + 1L]
    pos <- paste0("seq000000001\t20 bp.\tSSU: ",
      if (partial) "Not found" else "1-2",
      "\tITS1: 3-8\t5.8S: 9-12\tITS2: 13-17\tLSU: 18-20\t", warning)
    writeLines(rep(pos, if (duplicated_positions) 2 else 1), paste0(prefix, ".positions.txt"))
    writeLines("seq000000001\t20\tT\t1\t3", paste0(prefix, ".extraction.results"))
    writeLines(c(">seq000000001", if (wrong) "CCGGTT" else "TTAACC"),
               paste0(prefix, ".ITS1.fasta"))
  }
  local_mocked_bindings(.extract_find_tool = function(x) x,
                        .extract_run_tool = fake_run, .package = "metacleaner")
  x <- c(a = "AACCGGTTAACCGGTTAACC")
  run <- function(...) extract_barcodes(x, method = "itsx", marker = "ITS1",
                                        only_full = FALSE, ...)
  expect_identical(run()$sequences, c(a = "TTAACC"))
  wrong <- TRUE
  expect_equal(run(allow_partial = TRUE)$flagged$reason, "itsx_fasta_mismatch")
  wrong <- FALSE
  partial <- TRUE
  z <- run()
  expect_length(z$sequences, 0)
  expect_equal(z$flagged$reason, "partial_itsx_region")
  expect_equal(z$flagged$itsx_completeness, "partial")
  expect_true(z$flagged$itsx_fasta_match)
  expect_identical(run(allow_partial = TRUE)$sequences, c(a = "TTAACC"))
  expect_equal(run(allow_partial = TRUE)$coordinates$itsx_completeness, "partial")
  partial <- FALSE
  warning <- "Broken or partial sequence, only partial 5.8S! "
  expect_equal(run(allow_partial = TRUE)$flagged$reason, "problematic_itsx_region")
  warning <- "Chimeric! "
  expect_equal(run(allow_partial = TRUE)$flagged$reason, "problematic_itsx_region")
  warning <- ""
  expect_equal(run(min_length = 7)$flagged$reason, "length_out_of_range")
  duplicated_positions <- TRUE
  expect_equal(run()$flagged$reason, "ambiguous_itsx_regions")
  for (value in list(NA, "F", 1, logical())) {
    expect_error(extract_barcodes(x, method = "itsx", only_full = value), "only_full")
    expect_error(extract_barcodes(x, method = "itsx", allow_partial = value), "allow_partial")
  }
})

test_that("ITSx preserves nonnumeric and missing-boundary problem metadata", {
  p <- tempfile()
  d <- tempfile()
  on.exit(unlink(c(p, d)))
  writeLines(paste0("seq1\t20 bp.\tSSU: Not found\tITS1: Not found",
    "\t5.8S: No end\tITS2: 13-17\tLSU: 18-20",
    "\tBroken or partial sequence, only partial 5.8S! "), p)
  writeLines("seq1\t20\tT\t0\t3", d)
  z <- .extract_parse_itsx(p, d, c("ITS1", "5.8S", "ITS2"), include_missing = TRUE)
  expect_equal(z$itsx_completeness, c("not_found", "partial", "partial"))
  expect_equal(z$itsx_region, c("Not found", "No end", "13-17"))
  expect_true(all(z$itsx_problematic))
  expect_true(all(is.na(z$start[1:2])))
  writeLines("seq1\t20 bp.\tSSU: 1-2\tITS1: 3-8\t5.8S: 10-12", p)
  z <- .extract_parse_itsx(p, d, "ITS1")
  expect_false(z$itsx_flanks_complete) # A numeric but non-adjacent flank is insufficient.
  writeLines("seq1\t20 bp.\tITS1: 3-21", p)
  expect_error(.extract_parse_itsx(p, d, "ITS1"), "out-of-bounds")
  writeLines("seq1\t20\tT\t?", d)
  expect_error(.extract_parse_itsx(p, d, "ITS1"), "Main/Compl")
})
