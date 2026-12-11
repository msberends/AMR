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

# READ DATA ----

# files are retrieved from https://github.com/WHONET-Development/AMRIE/tree/main/AMRIE.Library/Resources

github_repo <- "https://raw.githubusercontent.com/WHONET-Development/AMRIE/main/AMRIE.Library/Resources"
file_organisms <- file.path(github_repo, "Organisms.txt")
file_breakpoints <- file.path(github_repo, "Breakpoints.txt")
file_antibiotics <- file.path(github_repo, "Antibiotics.txt")

# all names per WHONET code, i.e. the current name (TAXONOMIC_STATUS "C") and older names ("O")
whonet_organisms_all <- read_tsv(file_organisms, na = c("", "NA", "-"), show_col_types = FALSE, guess_max = Inf) |>
  mutate(ORGANISM_CODE = toupper(WHONET_ORG_CODE))
# one row per code with its current name
whonet_organisms_raw <- whonet_organisms_all |>
  filter(TAXONOMIC_STATUS == "C")

whonet_breakpoints_raw <- read_tsv(file_breakpoints, na = c("", "NA", "-"), show_col_types = FALSE, guess_max = Inf) |>
  filter(GUIDELINES %in% c("CLSI", "EUCAST"))

whonet_antibiotics_raw <- read_tsv(file_antibiotics, na = c("", "NA", "-"), show_col_types = FALSE, guess_max = Inf) |>
  arrange(WHONET_ABX_CODE) |>
  distinct(WHONET_ABX_CODE, .keep_all = TRUE)

# MICROORGANISMS WHONET CODES ----

whonet_organisms <- whonet_organisms_raw |>
  select(ORGANISM_CODE, ORGANISM, SPECIES_GROUP, GBIF_TAXON_ID) |>
  # GBIF identifier, used if WHONET's name itself is not in the microorganisms data set
  left_join(microorganisms |> distinct(mo_gbif = as.character(mo), gbif, status) |> filter(!is.na(gbif)), by = c("GBIF_TAXON_ID" = "gbif")) |>
  # remove duplicates
  arrange(ORGANISM_CODE, GBIF_TAXON_ID, status) |>
  distinct(ORGANISM_CODE, .keep_all = TRUE) |>
  select(-status) |>
  # add Enterobacterales, which is a subkingdom code in their data
  bind_rows(data.frame(ORGANISM_CODE = "ebc", ORGANISM = "Enterobacterales")) |>
  arrange(ORGANISM)


## Add new WHO codes to microorganisms.codes ----

# generate the mo codes and add their names
# Fuzzy matching alone (as.mo() with minimum_matching_score = 0.55) mapped WHONET names that are not in the microorganisms data set to unrelated taxa, e.g. "Vaginal flora" to Vagococcus, "Parasite" to Paracoccus and "Babesia bigemina" to Babesia divergens. A WHONET name is therefore matched exactly (case-insensitive, including outdated names), first as is and then after removing qualifiers such as subspecies notation, serotypes, biovars, and "sp.", then on its GBIF identifier, and otherwise to its genus. The code of the matched record itself is used, also if it is an outdated name, so that the WHONET code and the microorganism code remain relatable (e.g. EAE is Enterobacter aerogenes, B_ENTRBC_AERG, which as.mo() returns as Klebsiella aerogenes). The fuzzy result of as.mo() is only used where it is consistent with that exact match: the exact match must be the same taxon or one of its ancestors, every epithet of the fuzzy result must be spelled within one character of a word in WHONET's name (e.g. "Pneumocystis jiroveci"), and for a group all its words apart from "group" and "complex" must occur in WHONET's name (e.g. "Streptococcus, beta-haem. Group A" for Streptococcus Group A). WHONET names that match nothing become UNKNOWN, apart from descriptive groups such as "Gram negative rods".
message("Getting MO codes for WHONET input...")
# obvious errors in WHONET's names, corrected before matching
whonet_name_fixes <- c(
  "^Legionella interrogans" = "Leptospira interrogans", # the serovars of Leptospira interrogans are named "Legionella interrogans serovar ..."
  "^Agchylostoma " = "Ancylostoma ", # old spelling
  "^Salmonella Group ([A-Z])[0-9]+ " = "Salmonella Group \\1 " # subgroups such as C1 (O:7) belong to their group, e.g. Salmonella Group C
)
fix_whonet_name <- function(x) {
  for (i in seq_along(whonet_name_fixes)) x <- sub(names(whonet_name_fixes)[i], whonet_name_fixes[i], x)
  x
}
mo_fullname_lower <- tolower(microorganisms$fullname)
# the code of the record with this name, also if it is an outdated name
exact_mo <- function(x) {
  i <- match(tolower(trimws(x)), mo_fullname_lower)
  if (is.na(i)) NA_character_ else as.character(microorganisms$mo[i])
}
current_mo <- function(x) as.character(as.mo(as.character(x), keep_synonyms = FALSE, info = FALSE))
whonet_name_candidates <- function(x) {
  x <- gsub("\\s+", " ", trimws(x))
  no_parentheses <- gsub("\\s*\\([^)]*\\)", "", x)
  no_subsp <- gsub(" (ss|subsp)\\. ", " ", no_parentheses)
  no_comma <- sub(",.*$", "", no_subsp)
  as_complex <- sub(" group$", " complex", no_comma)
  no_qualifier <- sub(" (serotype|serovar|serogroup|biotype|biovar|genomovar|genomospecies|type|group|var\\.|DT|phage type|strain) .*$", "", no_comma, ignore.case = TRUE)
  no_sp <- sub(" spp?\\.?$", "", no_qualifier)
  words <- strsplit(no_sp, " ")[[1]]
  species <- if (length(words) >= 3) paste(words[1:2], collapse = " ") else no_sp
  unique(c(x, no_parentheses, no_subsp, no_comma, as_complex, no_qualifier, no_sp, species))
}
exact_whonet_mo <- function(x, genus_fallback = TRUE) {
  all_candidates <- whonet_name_candidates(x)
  candidates <- all_candidates
  # a candidate reduced to only the genus is a genus fallback, unless WHONET's name is the genus itself (e.g. "Arthrographis sp."), so that a consistent fuzzy result can still be more specific (e.g. "Streptococcus, beta-haemolytic")
  if (!grepl("^[^ ]+( spp?\\.?)?$", gsub("\\s*\\([^)]*\\)", "", trimws(x)))) {
    candidates <- candidates[grepl(" ", candidates)]
  }
  for (candidate in candidates) {
    out <- exact_mo(candidate)
    if (!is.na(out)) {
      return(out)
    }
  }
  # a complex named after several of its species, e.g. 'Mycobacterium avium-intracellulare complex'
  if (grepl(" complex$", all_candidates[1])) {
    out <- as.character(as.mo(all_candidates[1], info = FALSE))
    if (grepl("-C$", out)) {
      return(out)
    }
  }
  if (!genus_fallback) {
    return(NA_character_)
  }
  out <- exact_mo(strsplit(all_candidates[length(all_candidates)], " ")[[1]][1])
  if (!is.na(out) && mo_rank(out, keep_synonyms = TRUE) %in% "genus") out else NA_character_
}
fuzzy_is_consistent <- function(fuzzy, exact, whonet_name) {
  if (is.na(fuzzy) || is.na(exact) || fuzzy == "UNKNOWN") {
    return(FALSE)
  }
  fuzzy_current <- current_mo(fuzzy)
  ancestors <- c(fuzzy_current, current_mo(c(mo_genus(fuzzy_current), paste(mo_genus(fuzzy_current), mo_species(fuzzy_current)))))
  if (!current_mo(exact) %in% ancestors) {
    return(FALSE)
  }
  whonet_words <- strsplit(tolower(gsub("[^A-Za-z0-9 ]", " ", whonet_name)), " +")[[1]]
  fuzzy_words <- strsplit(tolower(gsub("[^A-Za-z0-9 ]", " ", gsub("\\s*\\([^)]*\\)", "", mo_name(fuzzy, language = NULL)))), " +")[[1]]
  fuzzy_words <- fuzzy_words[fuzzy_words != ""]
  if (mo_rank(fuzzy) %in% c("species", "subspecies")) {
    # every epithet within one character of a word in WHONET's name (the epithets, since the name of e.g. B_STRPT_MILL is "Milleri Group Streptococcus (MGS)")
    epithets <- tolower(c(mo_species(fuzzy, keep_synonyms = TRUE), mo_subspecies(fuzzy, keep_synonyms = TRUE)))
    epithets <- epithets[epithets != ""]
    all(vapply(epithets, function(w) any(adist(w, whonet_words) <= 1), logical(1)))
  } else {
    # the generic words of a group name need not occur, e.g. "Streptococcus viridans, alpha-hem." for Viridans Group Streptococcus
    all(fuzzy_words[!fuzzy_words %in% c("group", "complex")] %in% whonet_words)
  }
}
# The name that a code was named after is used, so that the code and the microorganism code remain relatable: of all names of a code (current and older ones) that exist in the microorganisms data set and refer to the same taxon, the one whose initials form the code, preferring an older name, e.g. EAE is Enterobacter aerogenes (current WHONET name: Klebsiella aerogenes) and CKR is Candida krusei (current WHONET name: Issatchenkia orientalis). Without such a name, the current WHONET name is used.
matches_code_initials <- function(code, name) {
  words <- strsplit(tolower(gsub("[^A-Za-z ]", " ", name)), " +")
  genus <- vapply(words, function(w) w[1], character(1))
  species <- vapply(words, function(w) if (length(w) >= 2) w[2] else "", character(1))
  code <- tolower(code)
  nchar(code) == 3 & substr(genus, 1, 1) == substr(code, 1, 1) & startsWith(species, substr(code, 2, 3))
}
# An older name is only used if it is an outdated name of the same taxon as the current WHONET name, since some older WHONET names refer to another taxon in the microorganisms data set, e.g. PCA "Pneumocystis carinii" (current WHONET name: Pneumocystis jirovecii).
current_whonet_mo <- whonet_organisms |>
  transmute(ORGANISM_CODE, current_taxon = current_mo(vapply(fix_whonet_name(ORGANISM), exact_whonet_mo, character(1), genus_fallback = FALSE, USE.NAMES = FALSE)))
whonet_name_by_initials <- whonet_organisms_all |>
  filter(ORGANISM_CODE %in% whonet_organisms$ORGANISM_CODE, matches_code_initials(ORGANISM_CODE, ORGANISM)) |>
  mutate(record = vapply(fix_whonet_name(ORGANISM), exact_whonet_mo, character(1), genus_fallback = FALSE, USE.NAMES = FALSE)) |>
  filter(!is.na(record)) |>
  left_join(current_whonet_mo, by = "ORGANISM_CODE") |>
  filter(TAXONOMIC_STATUS == "C" | current_mo(record) == current_taxon) |>
  arrange(ORGANISM_CODE, TAXONOMIC_STATUS != "O") |>
  distinct(ORGANISM_CODE, .keep_all = TRUE)
whonet_organisms <- whonet_organisms |>
  mutate(ORGANISM = coalesce(whonet_name_by_initials$ORGANISM[match(ORGANISM_CODE, whonet_name_by_initials$ORGANISM_CODE)], ORGANISM))
whonet_organisms |>
  filter(ORGANISM_CODE %in% whonet_name_by_initials$ORGANISM_CODE[whonet_name_by_initials$TAXONOMIC_STATUS == "O"]) |>
  select(ORGANISM_CODE, ORGANISM)

whonet_organisms <- whonet_organisms |>
  mutate(
    name_to_match = fix_whonet_name(ORGANISM),
    exact = vapply(name_to_match, exact_whonet_mo, character(1), genus_fallback = FALSE, USE.NAMES = FALSE),
    genus = vapply(name_to_match, exact_whonet_mo, character(1), USE.NAMES = FALSE),
    fuzzy = if_else(is.na(exact) & is.na(mo_gbif),
      as.character(as.mo(gsub("(sero[a-z]*| nontypable| non[-][a-zA-Z]+|var[.]| not .*|sp[.],.*|, .*variant.*|, .*toxin.*|, microaer.*| beta-haem[.])", "", name_to_match),
        minimum_matching_score = 0.55,
        keep_synonyms = TRUE,
        language = "en",
        info = FALSE
      )),
      NA_character_
    ),
    fuzzy_ok = mapply(fuzzy_is_consistent, fuzzy, genus, name_to_match, USE.NAMES = FALSE),
    mo = as.mo(case_when(
      ORGANISM %like% "Anaerobic" & ORGANISM %like% "negative" ~ "B_ANAER-NEG",
      ORGANISM %like% "Anaerobic" & ORGANISM %like% "positive" ~ "B_ANAER-POS",
      ORGANISM %like% "Anaerobic" ~ "B_ANAER",
      ORGANISM %like% "^(Non-fermenting )?Gram negative" ~ "B_GRAMN",
      ORGANISM %like% "^Gram positive" ~ "B_GRAMP",
      !is.na(exact) ~ exact,
      !is.na(mo_gbif) ~ mo_gbif,
      fuzzy_ok ~ fuzzy,
      !is.na(genus) ~ genus,
      TRUE ~ "UNKNOWN"
    ), keep_synonyms = TRUE),
    mo_name = mo_name(mo, keep_synonyms = TRUE, language = "en")
  )
if (interactive()) View(whonet_organisms)

organisms <- whonet_organisms |>
  transmute(code = toupper(ORGANISM_CODE), group = SPECIES_GROUP, mo, source = paste0("WHONET (", ORGANISM, ")")) |>
  mutate(name = mo_name(mo, keep_synonyms = TRUE)) |>
  arrange(code)

# self-defined codes in the MO table must be retained
existing_codes <- microorganisms$fullname[microorganisms$fullname %like% ".* \\("]
existing_codes <- gsub(".*\\((.*)\\)", "\\1", existing_codes)

organisms <- organisms |>
  filter(!code %in% existing_codes)

# some subspecies exist, while their upper species do not, add them as the species level:
subspp <- organisms |>
  filter(mo_species(mo, keep_synonyms = TRUE) == mo_subspecies(mo, keep_synonyms = TRUE) &
    mo_species(mo, keep_synonyms = TRUE) != "" &
    mo_genus(mo, keep_synonyms = TRUE) != "Salmonella") |>
  mutate(
    mo = as.mo(
      paste(
        mo_genus(mo, keep_synonyms = TRUE),
        mo_species(mo, keep_synonyms = TRUE)
      ),
      keep_synonyms = TRUE
    ),
    name = mo_name(mo, keep_synonyms = TRUE)
  )
organisms <- organisms |>
  filter(!code %in% subspp$code) |>
  bind_rows(subspp) |>
  arrange(code)

# add the groups, unless the group code is also an organism code (e.g. ABX), which then already has its microorganism
group_codes <- organisms |>
  filter(!is.na(group), !group %in% code) |>
  pull(group) |>
  unique()
organisms <- organisms |>
  bind_rows(tibble(
    code = group_codes,
    group = NA,
    mo = as.mo(group_codes, keep_synonyms = TRUE),
    name = mo_name(mo, keep_synonyms = TRUE),
    source = "WHONET (species group)"
  )) |>
  arrange(code, group) |>
  select(-group) |>
  distinct()
# remove WHONET placeholder organism code
organisms <- organisms |> filter(code != "XXX")

# 2023-07-08 SGM is also Strep gamma in WHONET, must only be Slowly-growing Mycobacterium
# 2024-06-14 still the case
# 2025-04-20 still the case
# 2026-03-27 still the case, but fixed using `existing_codes` above
organisms |> filter(code == "SGM")
# organisms <- organisms |>
#   filter(!(code == "SGM" & name %like% "Streptococcus"))
# this must be empty, e.g. a species group code that as.mo() resolves to another taxon than its organism code:
if (anyDuplicated(organisms$code) > 0) {
  print(organisms |> filter(code %in% code[duplicated(code)]))
  stop("WHONET organism code(s) resolve to more than one microorganism, see above")
}

saveRDS(organisms, "data-raw/organisms.rds", version = 2)

#---
# AT THIS POINT, `organisms` is clean and all entries have an mo code
#---

# update microorganisms.codes with the latest WHONET codes
microorganisms.codes2 <- microorganisms.codes |>
  # remove all old WHONET codes, whether we (in the end) keep them or not
  filter(!toupper(code) %in% toupper(organisms$code)) |>
  # and add the new ones
  bind_rows(organisms |> select(code, mo, source)) |>
  arrange(code) |>
  distinct(code, .keep_all = TRUE)
# new codes:
microorganisms.codes2$code[which(!microorganisms.codes2$code %in% microorganisms.codes$code)]
mo_name(microorganisms.codes2$mo[which(!microorganisms.codes2$code %in% microorganisms.codes$code)], keep_synonyms = TRUE)
microorganisms.codes2 <- microorganisms.codes2 |> distinct()

# Remap guard: an existing code must not silently start to point to another taxon, since that changes the result of as.mo() for users' data. Remaps that follow a taxonomic update (the outdated and the new code have the same current name) are accepted. All other remaps must be listed in data-raw/whonet_remaps_reviewed.csv, after checking the WHONET name against the old and the new microorganism, with `reviewed = TRUE` to accept the new microorganism, or `reviewed = REJECT` to keep the old one.
remaps <- microorganisms.codes |>
  transmute(code, mo_old = as.character(mo)) |>
  inner_join(microorganisms.codes2 |> transmute(code, mo_new = as.character(mo)), by = "code") |>
  filter(current_mo(mo_old) != current_mo(mo_new)) |>
  left_join(whonet_organisms |> transmute(code = ORGANISM_CODE, whonet_name = ORGANISM) |> distinct(code, .keep_all = TRUE), by = "code") |>
  mutate(name_old = mo_name(mo_old, keep_synonyms = TRUE, language = NULL), name_new = mo_name(mo_new, keep_synonyms = TRUE, language = NULL))
remaps_file <- "data-raw/whonet_remaps_reviewed.csv"
# a reviewed remap applies to the taxa, i.e. to the current names of the old and the new microorganism, so it still holds if another record of the same taxon is used (e.g. an outdated name)
remaps_listed <- read.csv(remaps_file, stringsAsFactors = FALSE, na.strings = "", colClasses = "character")
remap_key <- function(df) paste(df$code, current_mo(df$mo_old), current_mo(df$mo_new))
remaps_rejected <- remaps[remap_key(remaps) %in% remap_key(remaps_listed[remaps_listed$reviewed == "REJECT", ]), ]
remaps_unreviewed <- remaps[!remap_key(remaps) %in% remap_key(remaps_listed[remaps_listed$reviewed %in% c("TRUE", "REJECT"), ]), ]
if (nrow(remaps_unreviewed) > 0) {
  # unreviewed remaps are added to the file with `reviewed = FALSE`, so that only `reviewed` needs to be changed after checking them
  remaps_listed <- remaps_listed |>
    bind_rows(remaps_unreviewed[!remap_key(remaps_unreviewed) %in% remap_key(remaps_listed), ] |> mutate(reviewed = "FALSE")) |>
    select(code, whonet_name, mo_old, name_old, mo_new, name_new, any_of("assessment"), reviewed) |>
    arrange(code)
  write.csv(remaps_listed, remaps_file, row.names = FALSE, na = "")
  print(as.data.frame(remaps_unreviewed |> select(code, whonet_name, name_old, name_new)))
  stop(
    nrow(remaps_unreviewed), " WHONET code(s) would point to another microorganism, see above. ",
    "Review them in ", remaps_file, " and set `reviewed` to TRUE (accept) or REJECT (keep the old microorganism)."
  )
}
# rejected remaps keep their old microorganism
i <- match(remaps_rejected$code, microorganisms.codes2$code)
microorganisms.codes2$mo[i] <- as.mo(remaps_rejected$mo_old, keep_synonyms = TRUE)
microorganisms.codes <- microorganisms.codes2

# Run this part to update ASIARS-Net:
# 2024-06-14: file not available anymore
# # start
# asiarsnet <- read_tsv("data-raw/WHONET/Codes/ASIARS_Net_Organisms_ForwardLookup.txt")
# asiarsnet <- asiarsnet |>
#   mutate(WHONET_Code = toupper(WHONET_Code)) |>
#   left_join(whonet_organisms |> mutate(WHONET_Code = toupper(ORGANISM_CODE))) |>
#   mutate(
#     mo1 = as.mo(ORGANISM_CODE),
#     mo2 = as.mo(ORGANISM)
#   ) |>
#   mutate(mo = if_else(mo2 == "UNKNOWN" | is.na(mo2), mo1, mo2)) |>
#   filter(!is.na(mo))
# insert1 <- asiarsnet |> transmute(code = WHONET_Code, mo)
# insert2 <- asiarsnet |> transmute(code = as.character(ASIARS_Net_Code), mo)
# # these will be updated
# bind_rows(insert1, insert2) |>
#   rename(mo_new = mo) |>
#   left_join(microorganisms.codes) |>
#   filter(mo != mo_new)
# microorganisms.codes <- microorganisms.codes |>
#   filter(!code %in% c(insert1$code, insert2$code)) |>
#   bind_rows(insert1, insert2) |>
#   arrange(code)
# # end

## Save to package ----
class(microorganisms.codes$mo) <- c("mo", "character")
microorganisms.codes <- AMR:::dataset_UTF8_to_ASCII(microorganisms.codes)
usethis::use_data(microorganisms.codes, overwrite = TRUE, compress = "xz", version = 2)
rm(microorganisms.codes)
devtools::load_all()


# BREAKPOINTS ----

# now that we have the correct MO codes, get the breakpoints and convert them

# overview tables with row and column totals, for inspection only
with(whonet_breakpoints_raw, addmargins(table(GUIDELINES, BREAKPOINT_TYPE)))
with(whonet_breakpoints_raw |> filter(YEAR == format(Sys.Date(), "%Y")), addmargins(table(GUIDELINES, BREAKPOINT_TYPE)))
# compared to current
with(AMR::clinical_breakpoints, addmargins(table(GUIDELINES = gsub("[^a-zA-Z]", "", guideline), type)))

breakpoints <- whonet_breakpoints_raw |>
  mutate(code = toupper(ORGANISM_CODE)) |>
  left_join(bind_rows(
    microorganisms.codes |> filter(!code %in% c("ALL", "GEN")),
    # GEN (Generic) and ALL (All) are PK/PD codes
    data.frame(
      code = c("ALL", "GEN"),
      mo = rep(as.mo("UNKNOWN"), 2)
    )
  ))
# these ones lack an MO name, they cannot be used:
unknown <- breakpoints |>
  filter(is.na(mo)) |>
  pull(code) |>
  unique()
breakpoints |>
  filter(code %in% unknown) |>
  count(GUIDELINES, YEAR, ORGANISM_CODE, BREAKPOINT_TYPE, sort = TRUE)
# 2025-04-20: these codes are currently: cps, fso. No clue (are not in MO list of WHONET), and they are only ECOFFs, so remove them:
breakpoints <- breakpoints |>
  filter(!is.na(mo))

# and these ones have unknown antibiotics according to WHONET itself:
breakpoints |>
  filter(!WHONET_ABX_CODE %in% whonet_antibiotics_raw$WHONET_ABX_CODE) |>
  count(GUIDELINES, WHONET_ABX_CODE) |>
  mutate(
    ab = as.ab(WHONET_ABX_CODE, fast_mode = TRUE),
    ab_name = ab_name(ab)
  )
# 2025-04-20: these codes are currently: CFC, ROX, FIX, and N/A. CFC and FIX have the right replacements in `antimicrobials`, so we can safely use as.ab() later on
# 2026-10-09: ROX is not: as.ab("ROX") returns cefuroxime, see `whonet_ab_recode` below
# the NAs are for M. tuberculosis, they are empty breakpoints
breakpoints <- breakpoints |>
  filter(!is.na(WHONET_ABX_CODE))

# a WHONET code can also exist in `antimicrobials` as the code of another
# agent, or not be resolved correctly by as.ab(), so these are recoded (#308):
# - "STR" is streptomycin, but "STR" is streptoduocin here (streptomycin is "STR1")
# - "SUD" is sulbactam/durlobactam, but "SUD" is sulfadimethoxine here (sulbactam/durlobactam is "SUD1")
# - "ROX" is an old WHONET code for roxithromycin, only used for EUCAST 2011 (with the
#   same values as "RXT" in EUCAST 2012 and 2013), which as.ab() reads as cefuroxime
whonet_ab_recode <- c(STR = "STR1", SUD = "SUD1", ROX = "RXT")
recode_whonet_ab <- function(x) unname(ifelse(x %in% names(whonet_ab_recode), whonet_ab_recode[x], x))
# compare the code with WHONET's own name of the agent:
whonet_code_check <- breakpoints |>
  distinct(WHONET_ABX_CODE) |>
  left_join(whonet_antibiotics_raw |> select(WHONET_ABX_CODE, ANTIBIOTIC), by = "WHONET_ABX_CODE") |>
  filter(!is.na(ANTIBIOTIC)) |>
  mutate(
    by_code = as.ab(recode_whonet_ab(WHONET_ABX_CODE), info = FALSE),
    by_name = as.ab(ANTIBIOTIC, info = FALSE)
  ) |>
  filter(is.na(by_code) | is.na(by_name) | by_code != by_name)
# this must be empty:
if (nrow(whonet_code_check) > 0) {
  print(whonet_code_check)
  stop("WHONET antimicrobial code(s) do not match WHONET's own name of the agent, add them to `whonet_ab_recode`")
}


## Build new breakpoints table ----

breakpoints_new <- breakpoints |>
  filter(!is.na(WHONET_ABX_CODE)) |>
  transmute(
    guideline = paste(GUIDELINES, YEAR),
    type = ifelse(BREAKPOINT_TYPE == "ECOFF", "ECOFF", tolower(BREAKPOINT_TYPE)),
    host = ifelse(BREAKPOINT_TYPE == "ECOFF", "ECOFF", tolower(HOST)),
    method = TEST_METHOD,
    site = SITE_OF_INFECTION,
    mo = as.mo(mo),
    rank_index = case_when(
      is.na(mo_rank(mo, keep_synonyms = TRUE)) ~ 6, # for UNKNOWN, B_GRAMN, B_ANAER, B_ANAER-NEG, etc.
      mo_rank(mo, keep_synonyms = TRUE) %like% "(infra|sub)" ~ 1,
      mo_rank(mo, keep_synonyms = TRUE) == "species" ~ 2,
      mo_rank(mo, keep_synonyms = TRUE) == "species group" ~ 2.5,
      mo_rank(mo, keep_synonyms = TRUE) == "genus" ~ 3,
      mo_rank(mo, keep_synonyms = TRUE) == "family" ~ 4,
      mo_rank(mo, keep_synonyms = TRUE) == "order" ~ 5,
      TRUE ~ 6
    ),
    # some WHONET codes are another agent here, see `whonet_ab_recode` above
    ab = as.ab(recode_whonet_ab(WHONET_ABX_CODE)),
    ref_tbl = ifelse(type == "ECOFF" & is.na(REFERENCE_TABLE), "ECOFF", REFERENCE_TABLE),
    disk_dose = POTENCY,
    breakpoint_S = ifelse(type == "ECOFF" & is.na(S) & !is.na(ECV_ECOFF), ECV_ECOFF, S),
    breakpoint_R = ifelse(type == "ECOFF" & is.na(R) & !is.na(ECV_ECOFF), ECV_ECOFF, R),
    uti = ifelse(is.na(site), FALSE, gsub(".*(UTI|urinary|urine).*", "UTI", site) == "UTI"),
    is_SDD = !is.na(SDD),
    note = NA_character_
  ) |>
  # Greek symbols and EM dash symbols are not allowed by CRAN, so replace them with ASCII:
  mutate(disk_dose = disk_dose %>%
    gsub("μ", "mc", ., fixed = TRUE) %>% # this is 'mu', \u03bc
    gsub("µ", "mc", ., fixed = TRUE) %>% # this is 'micro', \u00b5 (yes, they look the same)
    gsub("–", "-", ., fixed = TRUE) %>%
    gsub("(?<=\\d)(?=[a-zA-Z])", " ", ., perl = TRUE)) |> # make sure we keep a space after a number, e.g. "1mcg" to "1 mcg"
  arrange(desc(guideline), mo, ab, type, method) |>
  filter(!(is.na(breakpoint_S) & is.na(breakpoint_R)) & !is.na(mo) & !is.na(ab)) |>
  distinct(guideline, type, host, ab, mo, method, site, breakpoint_S, .keep_all = TRUE)

# fix reference table names
if (interactive()) {
  breakpoints_new |>
    filter(guideline %like% "EUCAST", is.na(ref_tbl)) |>
    View()
}
breakpoints_new <- breakpoints_new |>
  mutate(ref_tbl = case_when(
    is.na(ref_tbl) & guideline %like% "EUCAST 202" ~ lead(ref_tbl),
    is.na(ref_tbl) ~ "Unknown",
    TRUE ~ ref_tbl
  ))

# clean disk zones
# WHONET uses an S breakpoint above 50 mm (e.g. 80 or 99) where the guideline has no S category for a zone diameter, e.g. EUCAST 2011 for cefuroxime oral in H. influenzae. These cannot be stored as zone diameters (as.disk() returns NA for values above 50 mm), so the WHONET value is kept in `S_above_50` and handled under "Zone diameters without S category" below, after the fixes for WHONET errors. Any other value outside 0-50 mm must stop the script.
breakpoints_new <- breakpoints_new |>
  mutate(
    S_above_50 = if_else(method == "DISK" & type != "ECOFF" & breakpoint_S > 50, breakpoint_S, NA_real_),
    breakpoint_S = if_else(is.na(S_above_50), breakpoint_S, NA_real_)
  )
invalid_disk <- breakpoints_new |>
  filter(method == "DISK" & ((!is.na(breakpoint_S) & (breakpoint_S < 0 | breakpoint_S > 50)) | (!is.na(breakpoint_R) & (breakpoint_R < 0 | breakpoint_R > 50))))
if (nrow(invalid_disk) > 0) {
  print(invalid_disk |> select(guideline, type, mo, ab, breakpoint_S, breakpoint_R))
  stop(nrow(invalid_disk), " zone diameter breakpoint(s) outside 0-50 mm that are not an S breakpoint of a guideline without S category, see above")
}
breakpoints_new[which(breakpoints_new$method == "DISK"), "breakpoint_S"] <- as.double(as.disk(breakpoints_new[which(breakpoints_new$method == "DISK"), "breakpoint_S", drop = TRUE]))
breakpoints_new[which(breakpoints_new$method == "DISK"), "breakpoint_R"] <- as.double(as.disk(breakpoints_new[which(breakpoints_new$method == "DISK"), "breakpoint_R", drop = TRUE]))

# regarding animal breakpoints, CLSI has adults and foals for horses, but only for amikacin - only keep adult horses
breakpoints_new |>
  filter(host %like% "foal") |>
  count(guideline, host, ab)
breakpoints_new <- breakpoints_new |>
  filter(host %unlike% "foal") |>
  mutate(host = ifelse(host %like% "horse", "horse", host))

# FIXES FOR WHONET ERRORS ----
m <- unique(as.double(as.mic(levels(as.mic(1)))))

# WHONET has no >1024 but instead uses 1025, 513, and 129, so as.mic() cannot be used to clean.
# instead, raise these one higher valid MIC factor level:
breakpoints_new |>
  filter(method == "MIC" & (!breakpoint_S %in% c(m, NA))) |>
  distinct(breakpoint_S)
breakpoints_new |>
  filter(method == "MIC" & (!breakpoint_R %in% c(m, NA))) |>
  distinct(breakpoint_R)
breakpoints_new[which(breakpoints_new$breakpoint_R == 129), "breakpoint_R"] <- m[which(m == 128) + 1]
breakpoints_new[which(breakpoints_new$breakpoint_R == 257), "breakpoint_R"] <- m[which(m == 256) + 1]
breakpoints_new[which(breakpoints_new$breakpoint_R == 513), "breakpoint_R"] <- m[which(m == 512) + 1]
breakpoints_new[which(breakpoints_new$breakpoint_R == 1025), "breakpoint_R"] <- m[which(m == 1024) + 1]


# a lot of R breakpoints are missing, but for CLSI this is required and can be set using as.sir(..., substitute_missing_r_breakpoint = TRUE/FALSE, ...)
# 2025-04-20/ For EUCAST, this should not be the case, only happens to old guideline now it seems
# 2026-03-27/ Now 2026 is in it as well, but making R same to S is fine
breakpoints_new |>
  filter(method == "MIC" & guideline %like% "EUCAST" & is.na(breakpoint_R)) |>
  count(guideline)
breakpoints_new[which(breakpoints_new$method == "MIC" & breakpoints_new$guideline %like% "EUCAST" & is.na(breakpoints_new$breakpoint_R)), "breakpoint_R"] <- breakpoints_new[which(breakpoints_new$method == "MIC" & breakpoints_new$guideline %like% "EUCAST" & is.na(breakpoints_new$breakpoint_R)), "breakpoint_S"]


# fix streptococci in WHONET table of EUCAST: Strep A, B, C and G must only include these groups and not all streptococci:
# 2026-03-27/ Only erroneous in EUCAST until 2024, it's fixed for 2025 and 2026, but we need to fix this historically too
breakpoints_new$mo[breakpoints_new$guideline %like% "EUCAST" & breakpoints_new$mo == "B_STRPT" & breakpoints_new$ref_tbl %like% "^strep.* a.* b.*c.*g"] <- as.mo("B_STRPT_ABCG")
# Haemophilus same error (must only be H. influenzae)
# 2026-03-27/ Only erroneous in EUCAST until 2024, it's fixed for 2025 and 2026, but we need to fix this historically too
breakpoints_new$mo[breakpoints_new$guideline %like% "EUCAST" & breakpoints_new$mo == "B_HMPHL" & breakpoints_new$ref_tbl %like% "^h.* influenzae"] <- as.mo("B_HMPHL_INFL")
# EUCAST says that for H. parainfluenzae the H. influenza rules can be used, so add them
breakpoints_new |>
  filter(method == "MIC" & guideline %like% "EUCAST" & mo %like% as.mo("B_HMPHL")) |>
  count(guideline, mo)
breakpoints_new <- breakpoints_new |>
  bind_rows(
    breakpoints_new |>
      filter(guideline %like% "EUCAST", mo == "B_HMPHL_INFL") |>
      mutate(mo = as.mo("B_HMPHL_PRNF"))
  ) |>
  arrange(desc(guideline), mo, ab, type, host, method) |>
  distinct()
# Achromobacter denitrificans is in WHONET included in their A. xylosoxidans table, must be removed
breakpoints_new <- breakpoints_new |> filter(mo != as.mo("Achromobacter denitrificans"))
# WHONET contains gentamicin breakpoints for viridans streptocci, which are intrinsic R - they meant genta-high, which is ALSO in their table, so we just remove gentamicin in viridans streptococci
breakpoints_new |> filter(mo == as.mo("Streptococcus viridans") & ab == "GEN")
breakpoints_new |> filter(mo == as.mo("Streptococcus viridans") & ab == "GEH")
breakpoints_new <- breakpoints_new |> filter(!(mo == as.mo("Streptococcus viridans") & ab == "GEN"))
# Nitrofurantoin in Staph (EUCAST) only applies to S. saprophyticus, while WHONET has the DISK correct but the MIC on genus level
breakpoints_new$mo[breakpoints_new$mo == "B_STPHY" & breakpoints_new$ab == "NIT" & breakpoints_new$guideline %like% "EUCAST"] <- as.mo("B_STPHY_SPRP")

# WHONET contains breakpoint for EUCAST that are not actually in EUCAST:
# IPM in M. morganii is not in it since v10
wrong <- with(breakpoints_new, guideline %like% "EUCAST" & ab == "IPM" & mo == as.mo("M. morganii") & ref_tbl != "ECOFF")
breakpoints_new |> filter(wrong)
breakpoints_new <- breakpoints_new |> filter(!wrong)
# Breakpoints for COPS were part of EUCAST until v11
wrong <- with(breakpoints_new, guideline %like% "EUCAST" & mo == as.mo("CoPS") & ref_tbl != "ECOFF")
breakpoints_new |> filter(wrong)
breakpoints_new <- breakpoints_new |> filter(!wrong)

# WHONET sets the 2023 breakpoints for SAM to MIC of 16/32 for Enterobacterales, should be MIC 8/32 like AMC (see issue #123 on github.com/msberends/AMR)
# 2024-02-22/ fixed now

# There's a problem with C. diff in EUCAST where breakpoint_R is missing - they are listed as normal human breakpoints but are ECOFF
# 2025-04-20/ fixed now

# WHONET sets for EUCAST 2026 TMP breakpoints for all Klebsiella, but this is now only for non-aerogenes species
kleb_spp <- microorganisms |>
  filter(rank == "species", genus == "Klebsiella", !species %in% c("", "aerogenes")) |>
  pull(mo)
kleb_tmp_mic <- breakpoints_new |>
  filter(guideline == "EUCAST 2026", method == "MIC", ab == "TMP", mo == as.mo("Klebsiella")) |>
  uncount(length(kleb_spp)) |>
  mutate(mo = kleb_spp)
kleb_tmp_disk <- breakpoints_new |>
  filter(guideline == "EUCAST 2026", method == "DISK", ab == "TMP", mo == as.mo("Klebsiella")) |>
  uncount(length(kleb_spp)) |>
  mutate(mo = kleb_spp)
breakpoints_new <- breakpoints_new |>
  filter(!(guideline == "EUCAST 2026" & ab == "TMP" & mo == as.mo("Klebsiella"))) |>
  bind_rows(
    kleb_tmp_mic,
    kleb_tmp_disk
  )

# WHONET contains wrong EUCAST breakpoints for enterococci/SXT: disk should be 23/23, not 21/50, and MIC should be 1/1, not 0.032/1
# applies to all previous years, since v11 (2011)
breakpoints_new |> filter(guideline %like% "EUCAST", ab == "SXT", mo == as.mo("Enterococcus"), type == "human")
breakpoints_new$breakpoint_S[breakpoints_new$guideline %like% "EUCAST" & breakpoints_new$ab == "SXT" & breakpoints_new$mo == as.mo("Enterococcus") & breakpoints_new$type == "human" & breakpoints_new$method == "DISK"] <- 23
breakpoints_new$breakpoint_R[breakpoints_new$guideline %like% "EUCAST" & breakpoints_new$ab == "SXT" & breakpoints_new$mo == as.mo("Enterococcus") & breakpoints_new$type == "human" & breakpoints_new$method == "DISK"] <- 23
breakpoints_new$breakpoint_S[breakpoints_new$guideline %like% "EUCAST" & breakpoints_new$ab == "SXT" & breakpoints_new$mo == as.mo("Enterococcus") & breakpoints_new$type == "human" & breakpoints_new$method == "MIC"] <- 1
breakpoints_new$breakpoint_R[breakpoints_new$guideline %like% "EUCAST" & breakpoints_new$ab == "SXT" & breakpoints_new$mo == as.mo("Enterococcus") & breakpoints_new$type == "human" & breakpoints_new$method == "MIC"] <- 1
# Also wrong EUCAST breakpoints for enterococci/TMP: disk should be 21/21, not 21/50, and MIC should be 1/1, not 0.032/1
breakpoints_new |> filter(guideline %like% "EUCAST", ab == "TMP", mo == as.mo("Enterococcus"), type == "human")
breakpoints_new$breakpoint_S[breakpoints_new$guideline %like% "EUCAST" & breakpoints_new$ab == "TMP" & breakpoints_new$mo == as.mo("Enterococcus") & breakpoints_new$type == "human" & breakpoints_new$method == "DISK"] <- 21
breakpoints_new$breakpoint_R[breakpoints_new$guideline %like% "EUCAST" & breakpoints_new$ab == "TMP" & breakpoints_new$mo == as.mo("Enterococcus") & breakpoints_new$type == "human" & breakpoints_new$method == "DISK"] <- 21
breakpoints_new$breakpoint_S[breakpoints_new$guideline %like% "EUCAST" & breakpoints_new$ab == "TMP" & breakpoints_new$mo == as.mo("Enterococcus") & breakpoints_new$type == "human" & breakpoints_new$method == "MIC"] <- 1
breakpoints_new$breakpoint_R[breakpoints_new$guideline %like% "EUCAST" & breakpoints_new$ab == "TMP" & breakpoints_new$mo == as.mo("Enterococcus") & breakpoints_new$type == "human" & breakpoints_new$method == "MIC"] <- 1

# Zone diameters without S category: for EUCAST, there is no breakpoint for the organism then, so these become blocking rows (see "Blocking rows" in the EUCAST script, reproduction_of_clinical_breakpoints_eucast.R). Other guidelines keep the R breakpoint, so that as.sir() can still return R, e.g. CLSI for fluconazole in C. glabrata (SDD >= 15 mm, R <= 14 mm, no S category). Rows whose S breakpoint was set by the fixes above are left alone.
no_S_category <- !is.na(breakpoints_new$S_above_50) & is.na(breakpoints_new$breakpoint_S)
breakpoints_new |>
  filter(no_S_category) |>
  select(guideline, type, mo, ab, S_above_50, breakpoint_R)
no_S_eucast <- no_S_category & breakpoints_new$guideline %like% "EUCAST"
breakpoints_new$note[no_S_eucast] <- paste0("[No breakpoint] EUCAST gives no S category for this zone diameter (S >= ", breakpoints_new$S_above_50[no_S_eucast], " mm in WHONET)")
breakpoints_new$breakpoint_R[no_S_eucast] <- NA_real_
breakpoints_new$site[no_S_eucast] <- NA_character_
no_S_other <- no_S_category & !no_S_eucast
breakpoints_new$note[no_S_other] <- paste0("[No S category] ", gsub(" .*", "", breakpoints_new$guideline[no_S_other]), " gives no S category for this zone diameter (S >= ", breakpoints_new$S_above_50[no_S_other], " mm in WHONET), so only R can be interpreted")
# a blocking row is only kept where the organism has no breakpoint of its own for that agent, method and UTI status
is_blocker <- grepl("^\\[No breakpoint\\] ", breakpoints_new$note)
has_own_bp <- breakpoints_new[!is_blocker, ] |> distinct(guideline, type, host, mo, ab, method, uti)
breakpoints_new <- bind_rows(
  breakpoints_new[!is_blocker, ],
  breakpoints_new[is_blocker, ] |> anti_join(has_own_bp, by = c("guideline", "type", "host", "mo", "ab", "method", "uti"))
) |>
  select(-S_above_50)
# S breakpoints must never be missing, except in blocking rows and for zone diameters without S category
missing_S <- breakpoints_new |>
  filter(is.na(breakpoint_S) & !grepl("^\\[(No breakpoint|No S category)\\] ", note))
if (nrow(missing_S) > 0) {
  print(missing_S |> select(guideline, type, mo, ab, method, breakpoint_S, breakpoint_R))
  stop(nrow(missing_S), " row(s) without S breakpoint, see above")
}

# WHONET still contains PK/PD rules for EUCAST >= 2024, but this was ended from v14 (2024) on
guideline_year <- function(x) as.integer(gsub("[^0-9]", "", x))
breakpoints_new <- breakpoints_new |>
  filter(!(guideline %like% "EUCAST" & guideline_year(guideline) >= 2024 & ref_tbl == "PK/PD"))

# WHONET still contains generic anaerobic rules for EUCAST >= 2021, but this was ended from v12 (2022) on
breakpoints_new <- breakpoints_new |>
  filter(!(guideline %like% "EUCAST" & guideline_year(guideline) >= 2022 & ref_tbl %like% "anaerob"))

# WHONET adds one log2 level to the R breakpoint for their software, e.g. in AMC in Enterobacterales:
# EUCAST 2023 guideline: S <= 8 and R > 8
#           WHONET file: S <= 8 and R >= 16
breakpoints_new |> filter(guideline == "EUCAST 2023", ab == "AMC", mo == "B_[ORD]_ENTRBCTR", method == "MIC")
# but this logic only works for CLSI - for an MIC outside the log2 range (e.g., 12) you must round up (i.e., 16)
# but for EUCAST, an MIC of 12 would now be considered I, which should be R, so correct those values:
breakpoints_new <- breakpoints_new |>
  mutate(breakpoint_R = ifelse(guideline %like% "EUCAST" & method == "MIC" & log2(breakpoint_R) - log2(breakpoint_S) != 0,
    pmax(breakpoint_S, breakpoint_R / 2),
    breakpoint_R
  ))
# fix disks as well
breakpoints_new |> filter(guideline == "EUCAST 2023", ab == "AMC", mo == "B_[ORD]_ENTRBCTR", method == "DISK")
breakpoints_new <- breakpoints_new |>
  mutate(breakpoint_R = ifelse(guideline %like% "EUCAST" & method == "DISK" & breakpoint_S - breakpoint_R != 0,
    breakpoint_R + 1,
    breakpoint_R
  ))


# check the strange duplicates
if (interactive()) {
  breakpoints_new |>
    mutate(id = paste(guideline, type, host, method, site, mo, ab, uti)) %>%
    filter(id %in% .$id[which(duplicated(id))]) |>
    arrange(desc(guideline)) |>
    View()
}
# 2024-06-19/ mostly ECOFFs, but there's no explanation in the whonet_breakpoints_raw df, we have to remove duplicates
# 2025-04-20/ same, most important one seems M. tuberculosis in CLSI (also in 2025)
breakpoints_new <- breakpoints_new |>
  distinct(guideline, type, host, method, site, mo, ab, uti, .keep_all = TRUE)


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
