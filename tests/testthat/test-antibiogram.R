# ==================================================================== #
# TITLE:                                                               #
# AMR: An R Package for Working with Antimicrobial Resistance Data     #
#                                                                      #
# SOURCE CODE:                                                         #
# https://github.com/msberends/AMR                                     #
#                                                                      #
# PLEASE CITE THIS SOFTWARE AS:                                        #
# Berends MS, Luz CF, Friedrich AW, et al. (2022).                     #
# AMR: An R Package for Working with Antimicrobial Resistance Data.    #
# Journal of Statistical Software, 104(3), 1-31.                       #
# https://doi.org/10.18637/jss.v104.i03                                #
#                                                                      #
# Developed at the University of Groningen and the University Medical  #
# Center Groningen in the Netherlands, in collaboration with many      #
# colleagues from around the world, see our website.                   #
#                                                                      #
# This R package is free software; you can freely use and distribute   #
# it for both personal and commercial purposes under the terms of the  #
# GNU General Public License version 2.0 (GNU GPL-2), as published by  #
# the Free Software Foundation.                                        #
# We created this package for both routine data analysis and academic  #
# research and it was publicly released in the hope that it will be    #
# useful, but it comes WITHOUT ANY WARRANTY OR LIABILITY.              #
#                                                                      #
# Visit our website for the full manual and a complete tutorial about  #
# how to conduct AMR data analysis: https://amr-for-r.org              #
# ==================================================================== #

test_that("test-antibiogram.R", {
  skip_on_cran()

  # 'I' follows the guideline, see section 'Interpretation of SIR' in ?as.sir
  get_gen <- function(...) suppressWarnings(antibiogram(example_isolates, antimicrobials = "GEN", ab_transform = NULL, formatting_type = 1, ...))$GEN
  gen_eucast <- get_gen(guideline = "EUCAST")
  gen_clsi <- get_gen(guideline = "CLSI")
  expect_true(all(gen_eucast >= gen_clsi, na.rm = TRUE) && any(gen_eucast > gen_clsi, na.rm = TRUE))
  expect_error(antibiogram(example_isolates, antimicrobials = "GEN", guideline = NULL))
  # the deprecated combine_SI must be followed literally if set, regardless of the guideline
  expect_identical(get_gen(combine_SI = TRUE, guideline = "CLSI"), gen_eucast)
  expect_identical(get_gen(combine_SI = FALSE, guideline = "EUCAST"), gen_clsi) # identical since example_isolates contains no SDD

  # isolates of unknown species must be included, also in WISCA
  set.seed(1)
  wisca_all <- suppressMessages(wisca(example_isolates, antimicrobials = "GEN", simulations = 100, info = FALSE, guideline = "EUCAST"))
  set.seed(1)
  wisca_known <- suppressMessages(wisca(example_isolates[example_isolates$mo != "UNKNOWN", ], antimicrobials = "GEN", simulations = 100, info = FALSE, guideline = "EUCAST"))
  expect_true("UNKNOWN" %in% attributes(wisca_all)$wisca_parameters$mo)
  expect_false(identical(as.data.frame(wisca_all), as.data.frame(wisca_known)))

  # WISCA only includes pathogens that occur in a group and were tested for the regimen (#337)
  set.seed(337)
  wisca_data <- example_isolates[mo_domain(example_isolates$mo) == "Bacteria", ]
  wisca_data$grp <- sample(c("A", "B", "C"), nrow(wisca_data), replace = TRUE)
  wisca_strat <- suppressWarnings(wisca(wisca_data, antimicrobials = "MEM", syndromic_group = "grp", simulations = 5000, info = FALSE))
  wisca_params <- retrieve_wisca_parameters(wisca_strat)
  # no absent or untested pathogens
  expect_true(all(wisca_params$n_total > 0 & wisca_params$n_tested > 0))
  # each stratum equals the unstratified WISCA of its subset
  for (g in c("A", "B", "C")) {
    wisca_subset <- suppressWarnings(wisca(wisca_data[wisca_data$grp == g, ], antimicrobials = "MEM", simulations = 5000, info = FALSE))
    cov_strat <- attributes(wisca_strat)$long_numeric$coverage[attributes(wisca_strat)$long_numeric$syndromic_group == g]
    expect_true(abs(cov_strat - attributes(wisca_subset)$long_numeric$coverage) < 0.01)
    expect_identical(attributes(wisca_strat)$long_numeric$n_total[attributes(wisca_strat)$long_numeric$syndromic_group == g], attributes(wisca_subset)$long_numeric$n_total)
  }
  # untested pathogens have no influence
  wisca_untested <- wisca_data[1:20, ]
  wisca_untested$mo <- as.mo("Brucella melitensis")
  wisca_untested$MEM <- NA_sir_
  set.seed(337)
  wisca_without <- suppressWarnings(wisca(wisca_data, antimicrobials = "MEM", simulations = 1000, info = FALSE))
  set.seed(337)
  wisca_with <- suppressWarnings(wisca(rbind(wisca_data, wisca_untested), antimicrobials = "MEM", simulations = 1000, info = FALSE))
  expect_identical(attributes(wisca_with)$long_numeric, attributes(wisca_without)$long_numeric)
  expect_false("B_BRCLL_MLTN" %in% retrieve_wisca_parameters(wisca_with)$mo)
  # warning for a large prior weight of rare pathogens
  expect_warning(wisca(wisca_data, antimicrobials = "MEM", syndromic_group = "grp", simulations = 100, info = FALSE), "prior weight")
  # (expect_warning(..., NA) is not supported by tinytest)
  wisca_warnings <- character(0)
  withCallingHandlers(
    wisca(example_isolates, antimicrobials = "MEM", simulations = 100, info = FALSE),
    warning = function(w) {
      wisca_warnings <<- c(wisca_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("prior weight", wisca_warnings)))
  # the simulation draws must be named after their own regimen, also when their order differs from the output (#353)
  wisca_draws_test <- suppressWarnings(wisca(example_isolates, antimicrobials = c("AMP", "AMC", "MEM", "GEN", "AMP + GEN"), simulations = 100, info = FALSE))
  draws_means <- vapply(attributes(wisca_draws_test)$wisca_draws, mean, FUN.VALUE = double(1))
  wisca_cov <- attributes(wisca_draws_test)$long_numeric
  expect_equal(unname(draws_means[wisca_cov$ab]), wisca_cov$coverage)
  if (AMR:::pkg_is_available("dplyr", min_version = "1.0.0", also_load = TRUE)) {
    ab_grouped <- tryCatch(
      # pathogen names are translated, so test in English, which must also hold on systems in another language
      example_isolates %>%
        group_by(ward) %>%
        antibiogram(antimicrobials = "GEN", minimum = 0, formatting_type = 1, guideline = "EUCAST", language = "en"),
      warning = function(w) conditionMessage(w)
    )
    expect_inherits(ab_grouped, "antibiogram")
    expect_true(mo_shortname("UNKNOWN", language = NULL) %in% ab_grouped[[2]])
    expect_false(any(as.character(ab_grouped[[2]]) %in% c("UNKNOWN", "B_ESCHR_COLI")))
  }

  # Traditional antibiogram ----------------------------------------------


  ab0 <- antibiogram(example_isolates)

  # the column names of ab1 to ab6 and ab8 to ab9 are tested in English, which must also hold on systems in another language
  ab1 <- antibiogram(example_isolates,
    antimicrobials = c(aminoglycosides(), carbapenems()),
    language = "en"
  )

  ab2 <- antibiogram(example_isolates,
    antimicrobials = aminoglycosides(),
    ab_transform = "atc",
    mo_transform = "gramstain",
    language = "en"
  )

  ab3 <- antibiogram(example_isolates,
    antimicrobials = carbapenems(),
    ab_transform = "ab",
    mo_transform = "name",
    formatting_type = 1,
    language = "en"
  )

  expect_inherits(ab1, "antibiogram")
  expect_inherits(ab2, "antibiogram")
  expect_inherits(ab3, "antibiogram")
  expect_equal(colnames(ab1), c("Pathogen", "Amikacin", "Gentamicin", "Imipenem", "Kanamycin", "Meropenem", "Tobramycin"))
  expect_equal(colnames(ab2), c("Pathogen", "J01GB01", "J01GB03", "J01GB04", "J01GB06"))
  expect_equal(colnames(ab3), c("Pathogen", "IPM", "MEM"))
  expect_equal(ab3$MEM, c(52, NA, 100, 100, NA))

  # Combined antibiogram -------------------------------------------------

  # combined antibiogram yield higher empiric coverage
  ab4 <- antibiogram(example_isolates,
    antimicrobials = c("TZP", "TZP+TOB", "TZP+GEN"),
    mo_transform = "gramstain",
    language = "en"
  )

  ab5 <- antibiogram(example_isolates,
    antimicrobials = c("TZP", "TZP+TOB"),
    mo_transform = "gramstain",
    ab_transform = "name",
    sep = " & ",
    add_total_n = FALSE,
    language = "en"
  )

  expect_inherits(ab4, "antibiogram")
  expect_inherits(ab5, "antibiogram")
  expect_equal(colnames(ab4), c("Pathogen", "Piperacillin/tazobactam", "Piperacillin/tazobactam + Gentamicin", "Piperacillin/tazobactam + Tobramycin"))
  expect_equal(colnames(ab5), c("Pathogen", "Piperacillin/tazobactam", "Piperacillin/tazobactam & Tobramycin"))

  # Syndromic antibiogram ------------------------------------------------

  # the data set could contain a filter for e.g. respiratory specimens
  ab6 <- antibiogram(example_isolates,
    antimicrobials = c(aminoglycosides(), carbapenems()),
    syndromic_group = "ward",
    ab_transform = NULL,
    language = "en"
  )

  # with a custom language, though this will be determined automatically
  # (i.e., this table will be in Dutch on Dutch systems)
  ex1 <- example_isolates[which(mo_genus() == "Escherichia"), ]
  ab7 <- antibiogram(ex1,
    antimicrobials = aminoglycosides(),
    ab_transform = "name",
    syndromic_group = ifelse(ex1$ward == "ICU",
      "IC", "Geen IC"
    ),
    language = "nl"
  )

  expect_inherits(ab6, "antibiogram")
  expect_inherits(ab7, "antibiogram")
  expect_equal(colnames(ab6), c("Syndromic Group", "Pathogen", "AMK", "GEN", "IPM", "KAN", "MEM", "TOB"))
  expect_equal(colnames(ab7), c("Syndroomgroep", "Pathogeen", "Amikacine", "Gentamicine", "Tobramycine"))

  # Weighted-incidence syndromic combination antibiogram (WISCA) ---------

  # the data set could contain a filter for e.g. respiratory specimens
  ab8 <- suppressWarnings(antibiogram(example_isolates,
    antimicrobials = c("TZP", "TZP+TOB", "TZP+GEN"),
    wisca = TRUE,
    language = "en"
  ))

  expect_inherits(ab8, "antibiogram")
  expect_inherits(retrieve_wisca_parameters(ab8), "data.frame")
  expect_inherits(attributes(ab8)$long_numeric, "data.frame")
  expect_equal(colnames(ab8), c("Piperacillin/tazobactam", "Piperacillin/tazobactam + Gentamicin", "Piperacillin/tazobactam + Tobramycin"))

  # grouped tibbles
  if (AMR:::pkg_is_available("dplyr", min_version = "1.0.0", also_load = TRUE)) {
    expect_warning(
      ab9 <- example_isolates %>%
        group_by(ward, gender) %>%
        wisca(antimicrobials = c("TZP", "TZP+TOB", "TZP+GEN"), language = "en")
    )
    expect_equal(colnames(ab9), c("ward", "gender", "Piperacillin/tazobactam", "Piperacillin/tazobactam + Gentamicin", "Piperacillin/tazobactam + Tobramycin"))
  }

  # Parallel computing ----------------------------------------------------
  # Tests must pass even when only 1 core is available; parallel = TRUE then
  # silently falls back to sequential, but results must still be correct.

  if (AMR:::pkg_is_available("future.apply")) {
    set.seed(42)

    # sequential reference for WISCA
    wisca_seq <- suppressWarnings(suppressMessages(
      wisca(example_isolates, antimicrobials = c("TZP", "TZP+TOB", "TZP+GEN"), simulations = 100, info = FALSE)
    ))

    future::plan(future::multicore)

    # 1. parallel = TRUE produces the same antibiogram structure as sequential
    wisca_par <- suppressWarnings(suppressMessages(
      wisca(example_isolates, antimicrobials = c("TZP", "TZP+TOB", "TZP+GEN"), simulations = 100, parallel = TRUE, info = FALSE)
    ))
    expect_inherits(wisca_par, "antibiogram")
    expect_equal(colnames(wisca_par), colnames(wisca_seq))
    expect_true(isTRUE(attributes(wisca_par)$wisca))

    # 2. coverage values are non-NA and fall within [0, 1]
    ln <- attributes(wisca_par)$long_numeric
    expect_false(anyNA(ln$coverage))
    expect_false(anyNA(ln$lower_ci))
    expect_false(anyNA(ln$upper_ci))
    expect_true(all(ln$coverage >= 0 & ln$coverage <= 1))
    expect_true(all(ln$lower_ci <= ln$coverage))
    expect_true(all(ln$upper_ci >= ln$coverage))

    # 3. a second parallel run gives the same column names
    wisca_par2 <- suppressWarnings(suppressMessages(
      wisca(example_isolates, antimicrobials = c("TZP", "TZP+TOB", "TZP+GEN"), simulations = 100, parallel = TRUE, info = FALSE)
    ))
    expect_equal(colnames(wisca_par), colnames(wisca_par2))

    # 4. parallel with workers = 1 gives same structure as sequential
    future::plan(future::multicore, workers = 1)
    wisca_par1 <- suppressWarnings(suppressMessages(
      wisca(example_isolates, antimicrobials = c("TZP", "TZP+TOB", "TZP+GEN"), simulations = 100, parallel = TRUE, info = FALSE)
    ))
    expect_equal(colnames(wisca_seq), colnames(wisca_par1))

    # 5. grouped antibiogram in parallel yields identical structure to sequential
    if (AMR:::pkg_is_available("dplyr", min_version = "1.0.0", also_load = TRUE)) {
      future::plan(future::sequential)
      ab_grp_seq <- suppressWarnings(suppressMessages(
        example_isolates %>%
          group_by(ward) %>%
          wisca(antimicrobials = c("TZP", "TZP+TOB"), simulations = 50, info = FALSE)
      ))
      future::plan(future::multicore)
      ab_grp_par <- suppressWarnings(suppressMessages(
        example_isolates %>%
          group_by(ward) %>%
          wisca(antimicrobials = c("TZP", "TZP+TOB"), simulations = 50, parallel = TRUE, info = FALSE)
      ))
      expect_equal(colnames(ab_grp_seq), colnames(ab_grp_par))
      expect_equal(nrow(ab_grp_seq), nrow(ab_grp_par))
    }

    # 6. parallel and sequential use the same WISCA parameters and give the same coverage (#337)
    set.seed(337)
    wisca_data <- example_isolates[mo_domain(example_isolates$mo) == "Bacteria", ]
    wisca_data$grp <- sample(c("A", "B", "C"), nrow(wisca_data), replace = TRUE)
    future::plan(future::sequential)
    wisca_strat_seq <- suppressWarnings(wisca(wisca_data, antimicrobials = "MEM", syndromic_group = "grp", simulations = 5000, info = FALSE))
    future::plan(future::multicore)
    wisca_strat_par <- suppressWarnings(wisca(wisca_data, antimicrobials = "MEM", syndromic_group = "grp", simulations = 5000, parallel = TRUE, info = FALSE))
    expect_identical(retrieve_wisca_parameters(wisca_strat_par), retrieve_wisca_parameters(wisca_strat_seq))
    expect_true(all(retrieve_wisca_parameters(wisca_strat_par)$n_tested > 0))
    expect_true(all(abs(attributes(wisca_strat_par)$long_numeric$coverage - attributes(wisca_strat_seq)$long_numeric$coverage) < 0.01))

    # 7. parallel = TRUE without a plan raises an informative error
    future::plan(future::sequential)
    expect_error(
      suppressWarnings(wisca(example_isolates, antimicrobials = "TZP", parallel = TRUE, info = FALSE)),
      "non-sequential"
    )

    future::plan(future::sequential)
  }

  # Generate plots with ggplot2 or base R --------------------------------

  pdf(NULL) # prevent Rplots.pdf being created

  expect_silent(plot(ab1))
  expect_silent(plot(ab2))
  expect_silent(plot(ab3))
  expect_silent(plot(ab4))
  expect_silent(plot(ab5))
  expect_silent(plot(ab6))
  expect_silent(plot(ab7))
  expect_silent(plot(ab8))
  if (AMR:::pkg_is_available("dplyr", min_version = "1.0.0", also_load = TRUE)) {
    expect_silent(plot(ab9))
  }

  if (AMR:::pkg_is_available("ggplot2")) {
    expect_inherits(ggplot2::autoplot(ab1), "gg")
    expect_inherits(ggplot2::autoplot(ab2), "gg")
    expect_inherits(ggplot2::autoplot(ab3), "gg")
    expect_inherits(ggplot2::autoplot(ab4), "gg")
    expect_inherits(ggplot2::autoplot(ab5), "gg")
    expect_inherits(ggplot2::autoplot(ab6), "gg")
    expect_inherits(ggplot2::autoplot(ab7), "gg")
    expect_inherits(ggplot2::autoplot(ab8), "gg")
    if (AMR:::pkg_is_available("dplyr", min_version = "1.0.0", also_load = TRUE)) {
      expect_inherits(ggplot2::autoplot(ab9), "gg")
    }
  }
})
