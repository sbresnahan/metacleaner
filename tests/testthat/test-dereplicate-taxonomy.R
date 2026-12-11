derep_tax_fixture <- function(ids, taxid = "1", genus = "Malus",
                              species = "Malus domestica") {
  data.frame(id = ids, taxid = taxid, genus = genus, species = species,
             stringsAsFactors = FALSE)
}

test_that("normalization preserves biological missingness and accepts aliases", {
  tab <- data.frame(Accession = c("a", "b"), taxonomy_id = c(" 1 ", "0"),
                    Superkingdom = c(" Eukaryota ", "unknown"),
                    Genus = c("g__Malus", "Malus"),
                    Species = c("s__Malus domestica", "s__"),
                    stringsAsFactors = FALSE)
  out <- normalize_taxonomy(tab, ids = c("b", "absent", "a"))
  expect_identical(names(out), c("id", "taxid", taxonomic_ranks()))
  expect_identical(out$id, c("b", "absent", "a"))
  expect_identical(out$species, c(NA_character_, NA_character_, "Malus domestica"))
  expect_identical(out$taxid, c(NA_character_, NA_character_, "1"))
  expect_identical(out$domain, c(NA_character_, NA_character_, "Eukaryota"))
  expect_true(all(is.na(out$family)))
  expect_true(all(is.na(out[2, -1L])))
  expect_identical(normalize_taxonomy(out), out)
})

test_that("taxonomy version fallback is unambiguous and conflicts are rejected", {
  tab <- derep_tax_fixture(c("A.1", "A.2", "B"), taxid = c("1", "2", "3"))
  out <- normalize_taxonomy(tab, ids = c("A.1", "A.3", "A", "B.9"))
  expect_identical(out$taxid, c("1", NA_character_, NA_character_, "3"))
  expect_error(normalize_taxonomy(rbind(tab, transform(tab[1, ], taxid = "4"))),
               "Conflicting taxonomy")
  expect_equal(nrow(normalize_taxonomy(rbind(tab, tab))), 3L)
  tab$taxid[2] <- "1"
  expect_identical(normalize_taxonomy(tab, ids = "A.3")$taxid, "1")
})

test_that("local taxonomy files retain real missing ranks", {
  f <- tempfile(fileext = ".tsv")
  on.exit(unlink(f))
  writeLines(c("a\tk__Eukaryota;g__Malus;s__Malus domestica",
               "b\tk__Eukaryota;g__Malus;s__"), f)
  out <- normalize_taxonomy(f)
  expect_identical(out$genus, c("Malus", "Malus"))
  expect_true(all(is.na(out$family)))
  expect_true(is.na(out$species[2]))
  res <- dereplicate_by_taxonomy(c(a = "ACGT", b = "ACGT"), f)
  expect_length(res$sequences, 2L)
  expect_equal(res$summary$unresolved, 1L)
})

test_that("canonical exact keys handle reverse complements, palindromes and U/T", {
  x <- c(z = "aacgu", a = "AACGT", rev = "ACGTT", pal1 = "ATAT", pal2 = "atat",
         other_species = "AACGT", other_genus = "AACGT")
  tax <- derep_tax_fixture(names(x), taxid = c(rep("1", 5), "2", "3"),
                            genus = c(rep("Malus", 6), "Pyrus"),
                            species = c(rep("Malus domestica", 5), "Malus sieversii",
                                        "Pyrus communis"))
  res <- dereplicate_by_taxonomy(x, tax)
  expect_setequal(names(res$sequences), c("a", "pal1", "other_species", "other_genus"))
  expect_identical(res$sequences, x[names(res$sequences)])
  expect_identical(res$map$id, names(x))
  expect_identical(res$map$representative, c("a", "a", "a", "pal1", "pal1",
                                            "other_species", "other_genus"))
  expect_identical(res$map$strand, c("+", "+", "-", "+", "+", "+", "+"))
  expect_equal(res$summary$exact_removed, 3L)
  expect_identical(res$taxonomy$id, names(res$sequences))
  expect_equal(nrow(res$ambiguous_groups), 1L)
  expect_equal(res$ambiguous_groups$n_lineages, 3L)
  expect_equal(res$ambiguous_groups$n_records, 5L)
  expect_true(all(!is.na(res$map$ambiguous_group[c(1:3, 6:7)])))
  expect_true(all(is.na(res$map$ambiguous_group[4:5])))
  expect_setequal(res$ambiguous_groups$ids[[1]], names(x)[c(1:3, 6:7)])

  forward <- dereplicate_by_taxonomy(x, tax, both_strands = FALSE)
  expect_true("rev" %in% names(forward$sequences))
  expect_identical(forward$map$representative[forward$map$id == "z"], "a")
  expect_true(all(forward$map$strand == "+"))
})

test_that("different species and taxids never merge at genus rank", {
  x <- c(a = "ACGT", b = "ACGT", c = "ACGT", d = "ACGT", e = "ACGT")
  tax <- derep_tax_fixture(names(x), taxid = c("1", "2", "1", NA, NA),
                            species = c("Malus domestica", "Malus domestica",
                                        "Malus sieversii", "Malus domestica",
                                        "Malus sieversii"))
  res <- dereplicate_by_taxonomy(x, tax, rank = "genus", containment = TRUE)
  expect_identical(res$sequences, x)
  expect_true(all(res$map$representative == names(x)))
  expect_equal(res$ambiguous_groups$n_lineages, 5L)
})

test_that("unresolved records are accession-specific, not a shared NA lineage", {
  x <- stats::setNames(rep("ACGT", 9), letters[1:9])
  tax <- derep_tax_fixture(letters[1:8], taxid = NA_character_,
                            genus = c(NA, NA, "Malus", "Malus", "Malus", "Malus",
                                      "Malus", "Malus"),
                            species = c(NA, NA, NA, NA, "Malus sp.", "Malus sp.",
                                        "Malus domestica", "Malus domestica"))
  res <- dereplicate_by_taxonomy(x, tax, rank = "genus", containment = TRUE)
  expect_equal(length(res$sequences), 8L)
  expect_identical(res$map$representative[1:6], letters[1:6])
  expect_identical(res$map$representative[7:9], c("g", "g", "i"))
  expect_equal(res$summary$unresolved, 7L)
  expect_equal(res$ambiguous_groups$n_lineages, 8L)
  expect_true(all(is.na(res$taxonomy$species[res$taxonomy$id %in% letters[1:4]])))

  taxid_only <- derep_tax_fixture(c("a", "b"), taxid = "123", genus = NA, species = NA)
  known <- dereplicate_by_taxonomy(x[1:2], taxid_only)
  expect_identical(names(known$sequences), "a")
  expect_true(all(known$map$resolved))
  # Unknown biology also prohibits cross-accession substring removal.
  missing <- dereplicate_by_taxonomy(c(a = "AACGTA", b = "ACG"),
                                     data.frame(id = character(0)),
                                     containment = TRUE)
  expect_identical(names(missing$sequences), c("a", "b"))
  expect_identical(missing$map$representative, c("a", "b"))
})

test_that("full biological lineages, including delimiters and missing fields, partition", {
  x <- c(a = "ACGT", b = "ACGT", c = "ACGT", d = "ACGT")
  tax <- derep_tax_fixture(names(x), taxid = NA_character_)
  tax$family <- c("A|B", "A", NA, "NA-name")
  tax$order <- c("C", "B|C", "known", "known")
  res <- dereplicate_by_taxonomy(x, tax)
  expect_identical(res$sequences, x)
  expect_equal(length(unique(res$map$lineage_group)), 4L)
})

test_that("within-lineage containment maps directly through exact and substring chains", {
  x <- c(short = "GAACTG", mid_copy = "ACGAACTGCAA",
         long = "GGTACGAACTGCAAGTCC", mid = "ACGAACTGCAA",
         short_rc = "CAGTTC", other = "GAACTG")
  tax <- derep_tax_fixture(names(x), taxid = c(rep("1", 5), "2"),
                            species = c(rep("Malus domestica", 5), "Malus sieversii"))
  exact <- dereplicate_by_taxonomy(x, tax)
  expect_length(exact$sequences, 4L)
  res <- dereplicate_by_taxonomy(x, tax, containment = TRUE, seed_length = 12)
  expect_setequal(names(res$sequences), c("long", "other"))
  expect_identical(res$map$representative, c(rep("long", 5), "other"))
  expect_identical(res$map$reason, c("containment", "containment", "representative",
                                    "containment", "containment", "representative"))
  expect_identical(res$map$strand, c("+", "+", "+", "+", "-", "+"))
  expect_identical(res$map$exact_representative[2], "mid")
  expect_true(all(res$map$representative %in% names(res$sequences)))
  expect_equal(res$summary$containment_removed, 4L)
  expect_equal(res$summary$ambiguous_groups, 1L)
  expect_identical(res$taxonomy$taxid, c("1", "2"))
  expect_identical(names(dereplicate_by_taxonomy(res$sequences, res$taxonomy,
                                                containment = TRUE)$sequences),
                   names(res$sequences))

  forward <- dereplicate_by_taxonomy(x, tax, containment = TRUE, both_strands = FALSE)
  expect_true("short_rc" %in% names(forward$sequences))
})

test_that("containment is longest-first with accession ties and short literal seeds", {
  x <- c(z_long = "CCACGAACTGCAATT", a_long = "TTACGAACTGCAAGG",
         mid = "ACGAACTGCAA", tiny = "A", ambiguous = "NN",
         ambiguous_long = "CCNNAC")
  tax <- derep_tax_fixture(names(x))
  res <- dereplicate_by_taxonomy(x, tax, containment = TRUE, both_strands = FALSE,
                                  seed_length = 999)
  expect_identical(res$map$representative[res$map$id == "mid"], "a_long")
  expect_identical(res$map$representative[res$map$id == "tiny"], "a_long")
  expect_identical(res$map$representative[res$map$id == "ambiguous"], "ambiguous_long")
  # N is a literal ambiguity symbol, not a wildcard for A/C/G/T.
  expect_true("ambiguous_long" %in% names(res$sequences))
  changed <- dereplicate_by_taxonomy(x[rev(seq_along(x))], tax[rev(seq_len(nrow(tax))), ],
                                      containment = TRUE, both_strands = FALSE)
  for (id in names(x)) {
    a <- res$map[res$map$id == id, -1L]
    b <- changed$map[changed$map$id == id, -1L]
    rownames(a) <- rownames(b) <- NULL
    expect_equal(a, b)
  }
})

test_that("all IUPAC complements and case-normalized U are exact", {
  x <- c(a = "ARYKMBVDHSWNUT", b = "AANWSDHBVKMRYT")
  x["b"] <- unname(reverse_complement(chartr("U", "T", x["a"])))
  x["b"] <- tolower(x["b"])
  tax <- derep_tax_fixture(names(x))
  res <- dereplicate_by_taxonomy(x, tax)
  expect_identical(names(res$sequences), "a")
  expect_identical(res$map$strand, c("+", "-"))
})

test_that("empty inputs and empty FASTA have typed, aligned empty outputs", {
  tab <- data.frame(id = character(0), species = character(0))
  for (x in list(character(0), stats::setNames(character(0), character(0)), NULL)) {
    res <- dereplicate_by_taxonomy(x, tab, containment = TRUE)
    expect_length(res$sequences, 0L)
    expect_equal(nrow(res$taxonomy), 0L)
    expect_equal(nrow(res$map), 0L)
    expect_equal(nrow(res$ambiguous_groups), 0L)
    expect_equal(res$summary$input, 0L)
    expect_equal(res$summary$retained, 0L)
    expect_type(res$map$id, "character")
    expect_type(res$map$representative, "character")
    expect_type(res$map$reason, "character")
    expect_type(res$map$strand, "character")
    expect_type(res$map$ambiguous_group, "integer")
  }
  f <- tempfile(fileext = ".fasta")
  on.exit(unlink(f))
  file.create(f)
  expect_equal(dereplicate_by_taxonomy(f, tab)$summary$input, 0L)
})

test_that("invalid input is rejected without silently losing accession provenance", {
  tax <- derep_tax_fixture("a")
  expect_error(dereplicate_by_taxonomy(c(a = "ACG", a = "AAA"), tax), "unique")
  expect_error(dereplicate_by_taxonomy(stats::setNames("ACG", ""), tax), "IDs")
  expect_error(dereplicate_by_taxonomy(c(a = NA_character_), tax), "IUPAC")
  expect_error(dereplicate_by_taxonomy(c(a = ""), tax), "IUPAC")
  expect_error(dereplicate_by_taxonomy(c(a = "AC-G"), tax), "IUPAC")
  expect_error(dereplicate_by_taxonomy(c("ACG", "AAA"), tax), "named character")
  expect_error(dereplicate_by_taxonomy(c(a = "ACG"), tax, both_strands = NA), "TRUE or FALSE")
  expect_error(dereplicate_by_taxonomy(c(a = "ACG"), tax, rank = "clade"), "recognized")
  expect_error(dereplicate_by_taxonomy(c(a = "ACG"), tax, identity = 99), "accepts only")
  expect_error(dereplicate_by_taxonomy(c(a = "ACG"), tax, seed_length = 1.1), "integer")
  f <- tempfile(fileext = ".fasta")
  on.exit(unlink(f))
  writeLines(c(">a", "ACG", ">b", ""), f)
  expect_error(dereplicate_by_taxonomy(f, tax), "non-empty")
  writeLines(c(">a", "ACG", ">a", "AAA"), f)
  expect_error(dereplicate_by_taxonomy(f, tax), "unique")
})

test_that("large exact duplicate collections use indexed keys, not pairwise comparisons", {
  # Deterministic DNA fixture, not simulated biological observations.
  codes <- vapply(seq_len(2000), function(i) {
    paste(c("A", "C", "G", "T")[(i %/% (4 ^ (0:7))) %% 4 + 1], collapse = "")
  }, character(1))
  x <- stats::setNames(rep(paste0(codes, "ACGTACGTACGT"), each = 10),
                       sprintf("id%05d", seq_len(20000)))
  res <- dereplicate_by_taxonomy(x, derep_tax_fixture(names(x)), both_strands = FALSE)
  expect_length(res$sequences, 2000L)
  expect_equal(res$summary$exact_removed, 18000L)
  expect_equal(res$summary$containment_comparisons, 0)
  expect_identical(res$map$id, names(x))
  expect_true(all(res$map$representative %in% names(res$sequences)))
})

test_that("containment index prunes unrelated candidate seeds", {
  codes <- vapply(seq_len(200), function(i) {
    paste(c("A", "C", "G", "T")[(i %/% (4 ^ (0:7))) %% 4 + 1], collapse = "")
  }, character(1))
  long <- paste0("TT", codes, "CGTACGTACTAG")
  short <- paste0(codes, "CGTACG")
  x <- stats::setNames(c(long, short), sprintf("s%03d", seq_len(400)))
  res <- dereplicate_by_taxonomy(x, derep_tax_fixture(names(x)), both_strands = FALSE,
                                  containment = TRUE, seed_length = 8)
  expect_equal(res$summary$containment_removed, 200L)
  expect_lt(res$summary$containment_comparisons, 400)
  expect_true(all(res$map$representative %in% names(res$sequences)))
})

test_that("indexed containment agrees with an exhaustive small-fixture oracle", {
  # Enumerate words rather than relying on random, potentially untested cases.
  alphabet <- c("A", "C", "G", "T", "N")
  words <- unlist(lapply(1:3, function(n) {
    grid <- expand.grid(rep(list(alphabet), n), stringsAsFactors = FALSE)
    apply(grid, 1L, paste0, collapse = "")
  }), use.names = FALSE)
  x <- stats::setNames(words, sprintf("word%03d", seq_along(words)))
  tid <- rep(c("1", "2", NA_character_), length.out = length(x))
  tax <- derep_tax_fixture(names(x), taxid = tid,
                            species = ifelse(is.na(tid), NA_character_,
                                             paste("Malus species", tid)))
  for (both in c(FALSE, TRUE)) {
    for (seed in c(1L, 2L, 12L)) {
      result <- dereplicate_by_taxonomy(x, tax, both_strands = both,
                                         containment = TRUE, seed_length = seed)
      retained <- integer(0)
      expected <- seq_along(x)
      rc <- unname(reverse_complement(x))
      for (i in order(-nchar(x), names(x), method = "radix")) {
        same <- retained[which(!is.na(tid[i]) & !is.na(tid[retained]) &
                                 tid[retained] == tid[i])]
        hits <- same[vapply(same, function(j) {
          grepl(x[i], x[j], fixed = TRUE) ||
            (both && grepl(rc[i], x[j], fixed = TRUE))
        }, logical(1))]
        if (length(hits)) expected[i] <- hits[1L] else retained <- c(retained, i)
      }
      expect_identical(result$map$representative, names(x)[expected])
      expect_setequal(names(result$sequences), names(x)[retained])
      expected_strand <- vapply(seq_along(x), function(i) {
        if (grepl(x[i], x[expected[i]], fixed = TRUE)) "+" else "-"
      }, character(1))
      expect_identical(result$map$strand, expected_strand)
    }
  }
})
