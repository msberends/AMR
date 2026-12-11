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

# This script runs in 20-30 minutes and renews all guidelines of CLSI and EUCAST!
# Run it with source("data-raw/_reproduction_scripts/reproduction_of_clinical_breakpoints.R")

library(dplyr)
library(readr)
library(tidyr)
devtools::load_all()

# BE SURE TO RUN data-raw/_reproduction_scripts/reproduction_of_microorganisms.groups.R FIRST TO GET THE GROUPS!

# For non-interactive use
if (!interactive()) {
  View <- glimpse
}

# WHONET-BASED BREAKPOINTS ----

# All rows except the EUCAST rows from v9.0 on come from the AMRIE files of WHONET
# (https://github.com/WHONET-Development/AMRIE/tree/main/AMRIE.Library/Resources), processed in
# reproduction_of_clinical_breakpoints_whonet.R. Its result `breakpoints_new` is stored in
# data-raw/whonet_breakpoints.rds, and is only rebuilt if its input changed: a new AMRIE commit,
# that script, or the data sets and files it depends on. data-raw/whonet_breakpoints.sha holds
# these, starting with the AMRIE commit SHA. Set `force_whonet <- TRUE` to rebuild anyway.
force_whonet <- FALSE
whonet_script <- "data-raw/_reproduction_scripts/reproduction_of_clinical_breakpoints_whonet.R"
whonet_cache <- "data-raw/whonet_breakpoints.rds"
whonet_key_file <- "data-raw/whonet_breakpoints.sha"
amrie_sha <- tryCatch(
  jsonlite::fromJSON("https://api.github.com/repos/WHONET-Development/AMRIE/commits?path=AMRIE.Library/Resources&per_page=1")$sha[1],
  error = function(e) NA_character_
)
whonet_key <- c(
  paste("AMRIE commit:", amrie_sha),
  paste("script:", unname(tools::md5sum(whonet_script))),
  paste("microorganisms:", readLines("data-raw/microorganisms.md5", warn = FALSE)),
  paste("microorganisms.groups:", readLines("data-raw/microorganisms.groups.md5", warn = FALSE)),
  paste("antimicrobials:", readLines("data-raw/ab.md5", warn = FALSE)),
  paste("remaps:", unname(tools::md5sum("data-raw/whonet_remaps_reviewed.csv")))
)
whonet_key_stored <- if (file.exists(whonet_key_file)) readLines(whonet_key_file, warn = FALSE) else character(0)
if (is.na(amrie_sha)) {
  if (!file.exists(whonet_cache) || isTRUE(force_whonet)) {
    stop("the latest AMRIE commit could not be retrieved from GitHub, and there is no WHONET-based cache to use")
  }
  warning("the latest AMRIE commit could not be retrieved from GitHub, so the stored WHONET-based breakpoints are used, which may be outdated")
  breakpoints_new <- readRDS(whonet_cache)
} else if (isTRUE(force_whonet) || !file.exists(whonet_cache) || !identical(whonet_key, whonet_key_stored)) {
  message("Rebuilding the WHONET-based breakpoints, as their input changed:\n  ", paste(setdiff(whonet_key, whonet_key_stored), collapse = "\n  "))
  source(whonet_script)
  saveRDS(breakpoints_new, whonet_cache, version = 2, compress = "xz")
  writeLines(whonet_key, whonet_key_file)
} else {
  message("Using the stored WHONET-based breakpoints (AMRIE commit ", substr(amrie_sha, 1, 7), "), as their input did not change")
  breakpoints_new <- readRDS(whonet_cache)
}


# CHECKS ----

breakpoints_new |> filter(guideline == "EUCAST 2026", ab == "AMC", mo == "B_[ORD]_ENTRBCTR", method == "MIC")
# compare with current version
clinical_breakpoints |> filter(guideline == "EUCAST 2025", ab == "AMC", mo == "B_[ORD]_ENTRBCTR", method == "MIC")

# must have "human" and "ECOFF"
breakpoints_new |> filter(mo == "B_STRPT_PNMN", ab == "AMP", guideline == "EUCAST 2020", method == "MIC")

# check dimensions
dim(breakpoints_new)
dim(clinical_breakpoints)


# Retrieve >= EUCAST 2019 directly from EUCAST ----

# This parses the EUCAST Clinical Breakpoint Tables in data-raw/ and creates
# `breakpoints_eucast`, `eucast_coverage` and merge_eucast_breakpoints(), used
# below to replace the WHONET-based human EUCAST rows that these tables cover
source("data-raw/_reproduction_scripts/reproduction_of_clinical_breakpoints_eucast.R")


# SAVE TO PACKAGE ----

# determine rank again now that some changes were made on taxonomic level (genus -> species)
breakpoints_new <- breakpoints_new |>
  mutate(rank_index = case_when(
    mo_rank(mo, keep_synonyms = TRUE) %like% "(infra|sub)" ~ 1,
    mo_rank(mo, keep_synonyms = TRUE) == "species" ~ 2,
    mo_rank(mo, keep_synonyms = TRUE) == "species group" ~ 2.5,
    mo_rank(mo, keep_synonyms = TRUE) == "genus" ~ 3,
    mo_rank(mo, keep_synonyms = TRUE) == "family" ~ 4,
    mo_rank(mo, keep_synonyms = TRUE) == "order" ~ 5,
    grepl("^B_ANAER", as.character(mo)) ~ 5.5, # anaerobes are more specific than a Gram stain
    mo != "UNKNOWN" ~ 6, # for B_GRAMN, etc.
    TRUE ~ 7
  ) +
    # a breakpoint of the same organism always precedes its blocking row
    if_else(grepl("^\\[No breakpoint\\] ", note), 0.1, 0)) |>
  # and arrange
  arrange(desc(guideline), mo, ab, type, host, method)

clinical_breakpoints <- merge_eucast_breakpoints(breakpoints_new, breakpoints_eucast, eucast_coverage)
# EUCAST MIC breakpoints as the dilutions EUCAST means, e.g., 0.064 for 0.06, with a note (#331), see reproduction_of_clinical_breakpoints_eucast.R
clinical_breakpoints <- eucast_mic_to_package_levels(clinical_breakpoints)

# Screening tests ----
# Every explicit screening test is stored under its screening agent, so that it can never be taken for a breakpoint of the regular agent (#328). The EUCAST rows from its own tables already are, see reproduction_of_clinical_breakpoints_eucast.R. This takes care of the WHONET-based rows, as decided in #328:
# - all rows with a site that states screening
# - high-level aminoglycoside tests: GEH and STH to GEH-S and STH-S (#347; as.sir() keeps accepting GEH and STH)
# - cefoxitin MIC for S. aureus and S. lugdunensis in EUCAST 2012-2018, which from 2019 on is labelled as screening
# - CLSI surrogate tests: cefoxitin for staphylococci, and pefloxacin for Salmonella
# EUCAST 2011-2013 rows without a label stay under the regular agent, also as decided in #328.
screening_year <- as.integer(gsub("[^0-9]", "", clinical_breakpoints$guideline))
screening_genus <- mo_genus(clinical_breakpoints$mo, keep_synonyms = TRUE, language = NULL)
is_human <- clinical_breakpoints$type == "human"
is_screening <- (!is.na(clinical_breakpoints$site) & grepl("screen", clinical_breakpoints$site, ignore.case = TRUE) & !grepl("-S$", as.character(clinical_breakpoints$ab))) |
  (is_human & clinical_breakpoints$guideline %like% "EUCAST" & screening_year %in% 2012:2018 & clinical_breakpoints$ab == "FOX" & clinical_breakpoints$method == "MIC" & as.character(clinical_breakpoints$mo) %in% c("B_STPHY_AURS", "B_STPHY_LGDN")) |
  (is_human & clinical_breakpoints$guideline %like% "CLSI" & clinical_breakpoints$ab == "FOX" & screening_genus %in% "Staphylococcus") |
  (is_human & clinical_breakpoints$guideline %like% "CLSI" & screening_year >= 2015 & clinical_breakpoints$ab == "PEF" & screening_genus %in% "Salmonella")
message("NOTE: ", sum(is_screening), " WHONET-based row(s) moved to their screening agent")
clinical_breakpoints$ab <- as.character(clinical_breakpoints$ab)
clinical_breakpoints$ab[is_screening] <- paste0(clinical_breakpoints$ab[is_screening], "-S")
clinical_breakpoints$ab[clinical_breakpoints$ab == "GEH"] <- "GEH-S"
clinical_breakpoints$ab[clinical_breakpoints$ab == "STH"] <- "STH-S"

# CLSI 2011-2019: Enterobacterales ----
# AMRIE has no CLSI Table 2A (Enterobacterales) breakpoints before 2020, except for cefazolin, and these were never in its public history (#335). Without them, as.sir() would fall back to the generic Gram-negative breakpoints of Table 2B-5, which are more lenient for e.g. third-generation cephalosporins and carbapenems. A blocking row for the order Enterobacterales makes as.sir() return NA with a warning instead. It is added for every agent with a CLSI Enterobacterales breakpoint in any year or a Table 2B-5 breakpoint in these years, for MIC and disk, unless a non-UTI breakpoint for the order exists. More specific rows, such as for Salmonella or E. coli, still apply. The note is what as.sir() recognises these rows by, see the warning in as_sir_method(). To be removed in AMR 3.2.0, together with all other breakpoints before 2020.
clsi_ent_years <- paste("CLSI", 2011:2019)
clsi_ent_note <- "[No breakpoint] CLSI breakpoints for Enterobacterales before 2020 are missing from the source (WHONET AMRIE), see #335"
clsi_ent_human <- clinical_breakpoints$type == "human" & clinical_breakpoints$guideline %like% "^CLSI"
clsi_ent_abs <- sort(unique(clinical_breakpoints$ab[clsi_ent_human & (clinical_breakpoints$mo == "B_[ORD]_ENTRBCTR" | (clinical_breakpoints$mo == "B_GRAMN" & clinical_breakpoints$guideline %in% clsi_ent_years))]))
clsi_ent_blocking <- expand.grid(guideline = clsi_ent_years, method = c("DISK", "MIC"), ab = clsi_ent_abs, stringsAsFactors = FALSE) |>
  anti_join(
    clinical_breakpoints |>
      filter(clsi_ent_human, mo == "B_[ORD]_ENTRBCTR", !uti %in% TRUE) |>
      distinct(guideline, method, ab),
    by = c("guideline", "method", "ab")
  ) |>
  mutate(
    type = "human",
    host = "human",
    site = NA_character_,
    # taken from the data, so that it has the same class as the column
    mo = clinical_breakpoints$mo[which(clinical_breakpoints$mo == "B_[ORD]_ENTRBCTR")[1]],
    rank_index = 5.1,
    ref_tbl = "Table 2A",
    disk_dose = NA_character_,
    breakpoint_S = NA_real_,
    breakpoint_R = NA_real_,
    uti = FALSE,
    is_SDD = FALSE,
    note = clsi_ent_note
  )
message("NOTE: ", nrow(clsi_ent_blocking), " blocking row(s) added for Enterobacterales in CLSI 2011-2019 (#335)")
clsi_ent_guideline_order <- unique(clinical_breakpoints$guideline)
clinical_breakpoints <- bind_rows(clinical_breakpoints, clsi_ent_blocking[, colnames(clinical_breakpoints)])
# the new rows go to the end of the rows of their guideline; order() is stable, so all other rows keep their order
clinical_breakpoints <- clinical_breakpoints[order(match(clinical_breakpoints$guideline, clsi_ent_guideline_order)), , drop = FALSE]
rm(clsi_ent_guideline_order, clsi_ent_years, clsi_ent_note, clsi_ent_human, clsi_ent_abs, clsi_ent_blocking)

if (any(!clinical_breakpoints$ab %in% AMR::antimicrobials$ab)) {
  stop("agent(s) missing from the antimicrobials data set: ", toString(unique(clinical_breakpoints$ab[!clinical_breakpoints$ab %in% AMR::antimicrobials$ab])))
}
clinical_breakpoints$ab <- as.ab(clinical_breakpoints$ab)
# a topical value of a screening agent is a screening test for topical use; topical cut-off values of a regular agent keep site "Topical" (#347)
clinical_breakpoints$site[grepl("-S$", as.character(clinical_breakpoints$ab)) & clinical_breakpoints$site %in% "Topical"] <- "Topical, Screen"

# Blocking rows ----
# A blocking row of EUCAST only stays if it has an effect: as.sir() must give another result without it (#326). This uses as.sir() itself, so that it follows the same fallback path. The most specific rows are compared first, so that of two blocking rows on one path, the row that is needed stays. The build stops if this leaves any row without an effect.
is_pruned_group <- clinical_breakpoints$type == "human" & grepl("EUCAST 20(19|2[0-9])", clinical_breakpoints$guideline)
blocking_key <- paste(clinical_breakpoints$guideline, clinical_breakpoints$ab, clinical_breakpoints$method)
keys_with_blocking <- unique(blocking_key[is_pruned_group & is.na(clinical_breakpoints$breakpoint_S) & is.na(clinical_breakpoints$breakpoint_R)])
keep_per_key <- parallel::mclapply(keys_with_blocking, function(key) {
  rows <- which(is_pruned_group & blocking_key == key)
  group <- clinical_breakpoints[rows, , drop = FALSE]
  kept <- rep(TRUE, nrow(group))
  for (i in order(group$rank_index)) {
    if (is.na(group$breakpoint_S[i]) && is.na(group$breakpoint_R[i])) {
      position <- sum(kept[seq_len(i)])
      if (!AMR:::blocking_row_is_needed(position, group[kept, , drop = FALSE])) {
        kept[i] <- FALSE
      }
    }
  }
  rows[!kept]
}, mc.cores = 8L, mc.preschedule = FALSE)
if (any(vapply(keep_per_key, inherits, logical(1), what = "try-error"))) {
  print(keep_per_key[vapply(keep_per_key, inherits, logical(1), what = "try-error")][[1]])
  stop("pruning blocking rows failed, see above")
}
rows_without_effect <- unlist(keep_per_key)
message("NOTE: ", length(rows_without_effect), " blocking row(s) of EUCAST removed, since as.sir() gives the same results without them")
if (length(rows_without_effect) > 0) {
  clinical_breakpoints <- clinical_breakpoints[-rows_without_effect, , drop = FALSE]
}
rm(is_pruned_group, blocking_key, keys_with_blocking, keep_per_key, rows_without_effect)

usethis::use_data(clinical_breakpoints, overwrite = TRUE, compress = "xz", version = 2)
rm(clinical_breakpoints)
devtools::load_all(".")
