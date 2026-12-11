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

VALID_SIR_LEVELS <- c("S", "SDD", "I", "R", "NI", "WT", "NWT", "NS")

#' Interpret MIC and Disk Diffusion as SIR, or Clean Existing SIR Data
#'
#' @description Clean up existing SIR values, or interpret minimum inhibitory concentration (MIC) values and disk diffusion diameters according to EUCAST or CLSI. [as.sir()] transforms the input to a new class [`sir`], which is an ordered [factor] containing the levels `S`, `SDD`, `I`, `R`, `NI`.
#'
#' Breakpoints are currently implemented from EUCAST `r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "EUCAST")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "EUCAST")$guideline)))` and CLSI `r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI")$guideline)))`, see *Details*. All breakpoints used for interpretation are available in our [clinical_breakpoints] data set.
#' @rdname as.sir
#' @param x Vector of values (for class [`mic`]: MIC values in mg/L, for class [`disk`]: a disk diffusion radius in millimetres).
#' @param mo A vector (or column name) with [character]s that can be coerced to valid microorganism codes with [as.mo()], can be left empty to determine it automatically.
#' @param ab A vector (or column name) with [character]s that can be coerced to a valid antimicrobial drug code with [as.ab()].
#' @param uti (Urinary Tract Infection) a vector (or column name) with [logical]s (`TRUE` or `FALSE`) to specify whether a UTI specific interpretation from the guideline should be chosen. For using [as.sir()] on a [data.frame], this can also be a column containing [logical]s or when left blank, the data set will be searched for a column 'specimen', and rows within this column containing 'urin' (such as 'urine', 'urina') will be regarded isolates from a UTI. If `uti` is `NA` (unknown), non-UTI breakpoints are preferred, and UTI breakpoints are only used if no non-UTI breakpoints exist for the drug-bug combination, which is noted in [sir_interpretation_history()]. With `uti = FALSE`, UTI breakpoints are never used. See *Examples*.
#' @inheritParams first_isolate
#' @param guideline A guideline name (or column name) to use for SIR interpretation. Defaults to `r AMR::clinical_breakpoints$guideline[1]` (the latest implemented EUCAST guideline in the [AMR::clinical_breakpoints] data set), but can be set with the package option [`AMR_guideline`][AMR-options]. Currently supports EUCAST (`r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "EUCAST")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "EUCAST")$guideline)))`) and CLSI (`r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI")$guideline)))`), see *Details*. Using a column name allows for straightforward interpretation of historical data, which must be analysed in the context of, for example, different years.
#' @param site The site or route that the isolate is interpreted for: a [character] vector of length 1 or `length(x)` (one site per isolate), or a column name. It accepts the codes `"systemic"`, `"iv"`, `"meningitis"`, `"endocarditis"`, `"pneumonia"`, `"mastitis"`, `"respiratory"`, `"metritis"`, `"genital"`, `"intestinal"`, `"other"`, `"non-meningitis"`, `"non-endocarditis"`, `"non-pneumonia"`, `"extraintestinal"`, `"soft tissue"`, `"skin"`, `"wounds"`, `"inhaled"`, `"oral"`, `"prophylaxis"`, `"uti"`, `"topical"` and `"decolonisation"`, as well as every site as used in the [clinical_breakpoints] data set, e.g. `"Intravenous"` or `"Uncomplicated urinary tract infection"`, all case-insensitive. Sites can be combined with a comma, e.g. `"iv, meningitis"`. `"decolonisation"` (nasal decolonisation) implies `"topical"`. If `site` is `NA` (default), any breakpoint matching all other criteria can apply, taken from most to least systemic site in the order just given; a breakpoint without a site takes the position of `"other"`, as both mean any site that is not listed next to it. If `site` is set, a breakpoint for a contradicting site is left out, e.g. `"meningitis"` leaves out `Non-meningitis`, while a breakpoint without a site still applies (except for `"topical"`, see below). `"other"` leaves out every breakpoint limited to an indication, and prefers a breakpoint without a site. Of the breakpoints that fit, the one that holds most of the sites set is preferred, e.g. `"topical, decolonisation"` prefers `Topical, Nasal decolonisation` over `Topical`. Related sites do not contradict each other: `"pneumonia"` and `"respiratory"`, `"metritis"` and `"genital"`, and `"soft tissue"`, `"skin"` and `"wounds"`. The code `"mastitis"` includes `Mammary gland`, and `"wounds"` includes `Abscesses`. The result is `NA` if only contradicting sites are available, also when PK/PD breakpoints exist. Breakpoints for topical use (site `Topical`) are only used with `site = "topical"`, and `site = "topical"` only uses these, so the result is `NA` if no breakpoint for topical use is available, even if a systemic breakpoint is. Note that these are mostly cut-off values and not clinical breakpoints, see *Topical Use* below. All choices are noted in [sir_interpretation_history()].
#' @param capped_mic_handling A [character] string that controls how MIC values with a cap (i.e., starting with `<`, `<=`, `>`, or `>=`) are interpreted. Supports the following options:
#'
#' `"none"`
#'   * `<=`, `<`, `>` and `>=` are ignored.
#'
#' `"conservative"`
#'   * `<=`, `<`, `>` and `>=` return `"NI"` (non-interpretable) if the *true* MIC could be at either side of the breakpoint.
#'   * This is the only mode that preserves uncertainty for ECOFFs.
#'
#' `"standard"` (default)
#'   * `<=` and `>=` return `"NI"` (non-interpretable) if the *true* MIC could be at either side of the breakpoint.
#'   * `<` always returns `"S"`, regardless of the breakpoint.
#'   * `>` always returns `"R"`, regardless of the breakpoint.
#'
#' `"lenient"`
#'   * `<=` and `<` always return `"S"`, regardless of the breakpoint.
#'   * `>=` and `>` always return `"R"`, regardless of the breakpoint.
#'
#' In all modes except `"none"`, a capped value is never forced to a category that the guideline does not provide for the drug-bug combination: if a breakpoint is missing, the result is `NA` as for uncapped values. EUCAST uses an off-scale S breakpoint of 0.001 mg/L to indicate that there is no S category (stored as 0.0001 in [clinical_breakpoints]; any S breakpoint of 0.001 or lower is treated as such). In that case, `<` and `<=` values that cannot be `"R"` return `"I"` (or `"SDD"`), and `"standard"` and `"lenient"` return `"I"` (or `"SDD"`) instead of `"S"`.
#'
#' The default `"standard"` setting ensures cautious handling of uncertain values while preserving interpretability. This option can also be set with the package option [`AMR_capped_mic_handling`][AMR-options].
#' @param as_wt_nwt A [logical] to return `"WT"`/`"NWT"` instead of `"S"`/`"R"`. Defaults to `TRUE` when using ECOFFs, i.e., when `breakpoint_type` is set to `"ECOFF"`.
#' @param add_intrinsic_resistance *(only useful when using a EUCAST guideline)* a [logical] to indicate whether intrinsic antibiotic resistance must also be considered for applicable bug-drug combinations, meaning that e.g. ampicillin will always return "R" in *Klebsiella* species. Determination is based on the [intrinsic_resistant] data set, that itself is based on `r format_eucast_version_nr(3.3)`.
#' @param substitute_missing_r_breakpoint A [logical] to indicate that a missing clinical breakpoints for R (resistant) must be substituted with R - the default is `FALSE`. Some (especially CLSI) breakpoints only have a breakpoint for S, meaning that the outcome can only be `"S"` or `NA`. Setting this to `TRUE` will convert the `NA`s in these cases to `"R"`. Can also be set with the package option [`AMR_substitute_missing_r_breakpoint`][AMR-options].
#' @param include_screening A [logical] to indicate that clinical breakpoints for screening are allowed. At default (`NULL`, can be set with the package option [`AMR_include_screening`][AMR-options]), these are only used for screening agents, e.g. `FOX-S`, but not for regular agents, e.g. `FOX`. Use `TRUE` to also use them for regular agents (with `FOX` then taking the breakpoints of `FOX-S`), and `FALSE` to never use them, which gives `NA` with a note for a screening agent.
#' @param include_PKPD A [logical] to indicate that PK/PD clinical breakpoints must be applied as a last resort - the default is `TRUE`. Can also be set with the package option [`AMR_include_PKPD`][AMR-options].
#' @param breakpoint_type The type of breakpoints to use, either `r vector_or(clinical_breakpoints$type, documentation = TRUE)`. ECOFF stands for Epidemiological Cut-Off values. The default is `"human"`, which can also be set with the package option [`AMR_breakpoint_type`][AMR-options]. If `host` is set to values of veterinary species, this will automatically be set to `"animal"`.
#' @param host A vector (or column name) with [character]s to indicate the host. Only useful for veterinary breakpoints, as it requires `breakpoint_type = "animal"`. The values can be any text resembling the animal species, even in any of the `r length(LANGUAGES_SUPPORTED)` supported languages of this package. For foreign languages, be sure to set the language with [set_AMR_locale()] (though it will be automatically guessed based on the system language).
#' @param language Language to convert values set in `host` when using animal breakpoints. Use one of these supported language names or [ISO 639-1 codes](https://en.wikipedia.org/wiki/ISO_639-1): `r vector_or(paste0(sapply(LANGUAGES_SUPPORTED_NAMES, function(x) x[[1]]), " (" , LANGUAGES_SUPPORTED, ")"), quotes = FALSE, sort = FALSE)`.
#' @param verbose A [logical] to indicate that all notes should be printed during interpretation of MIC values or disk diffusion values.
#' @param reference_data A [data.frame] to be used for interpretation, which defaults to the [clinical_breakpoints] data set. Changing this argument allows for using own interpretation guidelines. This argument must have the same column names as the [clinical_breakpoints] data set. Column types are coerced automatically where possible: the `mo` column is passed through [as.mo()], the `ab` column through [as.ab()], and plain character, numeric, or logical columns are cast to the expected type. When `reference_data` is manually set, the `guideline` argument is optional: if omitted (or if its value does not match any row in the custom data), all rows in `reference_data` are considered. If `guideline` is set to a value that exists in the `guideline` column of the custom data, only matching rows are used — useful when a single custom table contains multiple guidelines. For the R classification, the EUCAST convention is used by default: MIC values `> breakpoint_R` and disk diffusion values `< breakpoint_R` are classified as R, with values between `breakpoint_S` and `breakpoint_R` classified as I (or SDD). Only when using the standard [clinical_breakpoints] with a CLSI guideline are the closed-interval rules (`>= breakpoint_R` for MIC, `<= breakpoint_R` for disk) applied; custom `reference_data` always uses the open-interval (EUCAST) convention regardless of the guideline name.
#' @param threshold Maximum fraction of invalid antimicrobial interpretations of `x`, see *Examples*.
#' @param conserve_capped_values Deprecated, use `capped_mic_handling` instead.
#' @param ... For using on a [data.frame]: selection of columns to apply `as.sir()` to. Supports [tidyselect language][tidyselect::starts_with()] such as `where(is.mic)`, `starts_with(...)`, or `column1:column4`, and can thus also be [antimicrobial selectors][amr_selector()], e.g. `as.sir(df, penicillins())`.
#' @param enforce_method A [character] string to force interpretation as a specific method, useful when the S3 class of `x` is lost (e.g., when called from Python via rpy2). Must be one of `"auto"` (default), `"mic"`, or `"disk"`.
#'
#' Otherwise: arguments passed on to methods.
#' @details
#' *Note: The clinical breakpoints in this package were validated through, and imported from, [WHONET](https://whonet.org). The public use of this `AMR` package has been endorsed by both CLSI and EUCAST. See [clinical_breakpoints] for more information.*
#'
#' ### How it Works
#'
#' The [as.sir()] function can work in four ways:
#'
#' 1. For **cleaning raw / untransformed data**. The data will be cleaned to only contain valid values, namely: **S** for susceptible, **I** for intermediate or 'susceptible, increased exposure', **R** for resistant, **NI** for non-interpretable, and **SDD** for susceptible dose-dependent. Each of these can be set using a [regular expression][base::regex]. Furthermore, [as.sir()] will try its best to clean with some intelligence. For example, mixed values with SIR interpretations and MIC values such as `"<0.25; S"` will be coerced to `"S"`. Combined interpretations for multiple test methods (as seen in laboratory records) such as `"S; S"` will be coerced to `"S"`, but a value like `"S; I"` will return `NA` with a warning that the input is invalid.
#'
#' 2. For **interpreting minimum inhibitory concentration (MIC) values** according to EUCAST or CLSI. You must clean your MIC values first using [as.mic()], that also gives your columns the new data class [`mic`]. Also, be sure to have a column with microorganism names or codes. It will be found automatically, but can be set manually using the `mo` argument.
#'    * Example to apply using `dplyr`:
#'      ```r
#'      your_data %>% mutate_if(is.mic, as.sir)
#'      your_data %>% mutate(across(where(is.mic), as.sir))
#'      your_data %>% mutate_if(is.mic, as.sir, ab = "column_with_antibiotics", mo = "column_with_microorganisms")
#'      your_data %>% mutate_if(is.mic, as.sir, ab = c("cipro", "ampicillin", ...), mo = c("E. coli", "K. pneumoniae", ...))
#'
#'      # for veterinary breakpoints, also set `host`:
#'      your_data %>% mutate_if(is.mic, as.sir, host = "column_with_animal_species", guideline = "CLSI")
#'
#'      # fast processing with parallel computing (requires future.apply):
#'      as.sir(your_data, ..., parallel = TRUE)
#'      ```
#'    * Operators like "<=" will be considered according to the `capped_mic_handling` setting. At default, an MIC value of e.g. ">=2" will return "NI" (non-interpretable) if the breakpoint is 4-8; the *true* MIC could be at either side of the breakpoint. This is to prevent that capped values from raw laboratory data would not be treated conservatively.
#'    * **Note:** When using CLSI as the guideline, MIC values must be log2-based doubling dilutions. Values not in this format, will be automatically rounded up to the nearest log2 level as CLSI instructs, and a warning will be thrown.
#'
#' 3. For **interpreting disk diffusion diameters** according to EUCAST or CLSI. You must clean your disk zones first using [as.disk()], that also gives your columns the new data class [`disk`]. Also, be sure to have a column with microorganism names or codes. It will be found automatically, but can be set manually using the `mo` argument.
#'    * Example to apply using `dplyr`:
#'      ```r
#'      your_data %>% mutate_if(is.disk, as.sir)
#'      your_data %>% mutate(across(where(is.disk), as.sir))
#'      your_data %>% mutate_if(is.disk, as.sir, ab = "column_with_antibiotics", mo = "column_with_microorganisms")
#'      your_data %>% mutate_if(is.disk, as.sir, ab = c("cipro", "ampicillin", ...), mo = c("E. coli", "K. pneumoniae", ...))
#'
#'      # for veterinary breakpoints, also set `host`:
#'      your_data %>% mutate_if(is.disk, as.sir, host = "column_with_animal_species", guideline = "CLSI")
#'
#'      # fast processing with parallel computing (requires future.apply):
#'      as.sir(your_data, ..., parallel = TRUE)
#'      ```
#'
#' 4. For **interpreting a complete data set**, with automatic determination of MIC values, disk diffusion diameters, microorganism names or codes, and antimicrobial test results. This is done very simply by running `as.sir(your_data)`.
#'
#' **For points 2, 3 and 4: Use [sir_interpretation_history()]** to retrieve a [data.frame] with all results of all previous [as.sir()] calls. It also contains notes about interpretation, and the exact input and output values.
#'
#' ### Supported Guidelines
#'
#' For interpreting MIC values as well as disk diffusion diameters, currently implemented guidelines are:
#' - For **clinical microbiology**: EUCAST `r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "EUCAST" & type == "human")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "EUCAST" & type == "human")$guideline)))` and CLSI `r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI" & type == "human")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI" & type == "human")$guideline)))`;
#' - For **veterinary microbiology**: EUCAST `r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "EUCAST" & type == "animal")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "EUCAST" & type == "animal")$guideline)))` and CLSI `r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI" & type == "animal")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI" & type == "animal")$guideline)))`;
#' - For **ECOFFs** (Epidemiological Cut-off Values): EUCAST `r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "EUCAST" & type == "ECOFF")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "EUCAST" & type == "ECOFF")$guideline)))` and CLSI `r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI" & type == "ECOFF")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI" & type == "ECOFF")$guideline)))`.
#'
#' The `guideline` argument must be set to e.g., ``r paste0('"', subset(AMR::clinical_breakpoints, guideline %like% "EUCAST")$guideline[1], '"')`` or ``r paste0('"', subset(AMR::clinical_breakpoints, guideline %like% "CLSI")$guideline[1], '"')``. By simply using `"EUCAST"` (the default) or `"CLSI"` as input, the latest included version of that guideline will automatically be selected. Importantly, using a column name of your data instead, allows for straightforward interpretation of historical data that must be analysed in the context of, for example, different years.
#'
#' You can set your own data set using the `reference_data` argument. The `guideline` argument will then be ignored.
#'
#' It is also possible to set the default guideline with the package option [`AMR_guideline`][AMR-options] (e.g. in your `.Rprofile` file), such as:
#'
#' ```
#'   options(AMR_guideline = "CLSI")
#'   options(AMR_guideline = "CLSI 2018")
#'   options(AMR_guideline = "EUCAST 2020")
#'   # or to reset:
#'   options(AMR_guideline = NULL)
#' ```
#'
#' ### Topical Use
#'
#' EUCAST has not been able to determine clinical breakpoints for topical use. Its table for topical agents therefore holds *screening cut-off values* instead, which separate isolates with acquired resistance from wild-type isolates, but do not predict the clinical outcome of topical treatment. In the [clinical_breakpoints] data set, these are stored under the regular agent, e.g. `GEN` or `FUS`, with site `Topical`. Their interpretations are also returned as `"S"` and `"R"`, but are no clinical categories. The only clinical breakpoints for topical use are those of mupirocin (`MUP`) for nasal decolonisation of *Staphylococcus aureus*, which have the site `Topical, Nasal decolonisation` and are used with `site = "decolonisation"` (or `"topical, decolonisation"`). With `site = "topical"` alone, the topical cut-off value of mupirocin is used.
#'
#' Values for topical use are only applied with `site = "topical"`, which then never falls back to a systemic breakpoint:
#'
#' | Available for the agent and microorganism | `as.sir()` | `as.sir(site = "topical")` |
#' |:---|:---|:---|
#' | Only a systemic breakpoint | Systemic breakpoint | `NA` |
#' | Only a value for topical use | `NA` | Value for topical use |
#' | Both | Systemic breakpoint | Value for topical use |
#'
#' For example, for *S. aureus* and mupirocin in EUCAST 2020 to 2023, `site = "topical"` uses the topical cut-off value (S <= 1, R > 1 mg/L), and `site = "decolonisation"` the breakpoints for nasal decolonisation (S <= 1, R > 256 mg/L).
#'
#' Screening agents on the EUCAST table for topical agents (nalidixic acid, norfloxacin and pefloxacin, to screen for fluoroquinolone resistance) are stored under their screening agent with site `Topical, Screen`, and follow `include_screening` like every screening agent. Every use of a value for topical use is noted in [sir_interpretation_history()].
#'
#' ### Working with Veterinary Breakpoints
#'
#' When using veterinary breakpoints (i.e., setting `breakpoint_type = "animal"`), a column with animal species must be available or set manually using the `host` argument. The column must contain names like "dogs", "cats", "cattle", "swine", "horses", "poultry", or "aquatic". Other animal names like "goats", "rabbits", or "monkeys" are also recognised but may not be available in all guidelines. Matching is case-insensitive and accepts Latin-based synonyms (e.g., "bovine" for cattle and "canine" for dogs).
#'
#' Regarding choice of veterinary guidelines, these might be the best options to set before analysis:
#'
#' ```
#'   options(AMR_guideline = "CLSI")
#'   options(AMR_breakpoint_type = "animal")
#' ```
#'
###### TODO #317: When applying veterinary breakpoints (by setting `host` or by setting `breakpoint_type = "animal"`), the [CLSI VET09 guideline](https://clsi.org/standards/products/veterinary-medicine/documents/vet09/) will be applied to cope with missing animal species-specific breakpoints.
#'
#' ### After Interpretation
#'
#' After using [as.sir()], you can use the [interpretive_rules()] to (1) apply inferred susceptibility and resistance based on results of other antimicrobials and (2) apply intrinsic resistance based on taxonomic properties of a microorganism.
#'
#' To determine which isolates are multi-drug resistant, be sure to run [mdro()] (which applies the MDR/PDR/XDR guideline from 2012 at default) on a data set that contains S/I/R values. Read more about [detecting multidrug-resistant organisms here][mdro()].
#'
#' ### Other
#'
#' The function [is.sir()] detects if the input contains class `sir`. If the input is a [data.frame] or [list], it iterates over all columns/items and returns a [logical] vector.
#'
#' The base R function [as.double()] can be used to retrieve quantitative values from a `sir` object: `"S"` = 1, `"I"`/`"SDD"` = 2, `"R"` = 3. All other values are rendered `NA`. **Note:** Do not use `as.integer()`, since that (because of how R works internally) will return the factor level indices, and not these aforementioned quantitative values.
#'
#' The function [is_sir_eligible()] returns `TRUE` when a column contains at most 5% potentially invalid antimicrobial interpretations, and `FALSE` otherwise. The threshold of 5% can be set with the `threshold` argument. If the input is a [data.frame], it iterates over all columns and returns a [logical] vector.
#' @section Interpretation of SIR:
#' In 2019, the European Committee on Antimicrobial Susceptibility Testing (EUCAST) has decided to change the definitions of susceptibility testing categories S, I, and R (<https://www.eucast.org/bacteria/clinical-breakpoints-and-interpretation/definition-of-s-i-and-r/>).
#'
#' In aggregated analyses, such as proportions, counts, antibiograms, and plots, the 'I' category must be considered either susceptible or resistant. In epidemiological AMR data analysis, this follows the guideline: EUCAST considers 'I' susceptible, while CLSI considers 'I' resistant. The dose-dependent susceptibility of CLSI ('SDD') is always considered susceptible, as it equals what EUCAST defines as 'I'. All functions with a `guideline` argument for this purpose use these categories:
#'
#' | `guideline` | Susceptible | Resistant |
#' |---|---|---|
#' | `"EUCAST"` | S, SDD, I, WT | R, NWT, NS |
#' | `"CLSI"` | S, SDD, WT | I, R, NWT, NS |
#'
#' The values 'WT' (wild type) and 'NWT' (non-wild type) result from epidemiological cut-off values (ECOFFs) instead of clinical breakpoints. Since they are no clinical categories, 'WT' is always considered susceptible and 'NWT' always resistant, regardless of the guideline. The value 'NS' (non-susceptible) is always considered resistant, and 'NI' (non-interpretable) is always considered a missing result.
#'
#' The `guideline` argument can be:
#'
#' * **Left unset**, to use the package option [`AMR_guideline`][AMR-options], or `"EUCAST"` if this option is not set. In the latter case, a message is shown once per session (but not in R Markdown or Quarto documents); set the option to silence it.
#' * **`"EUCAST"`**, or any EUCAST version such as `"EUCAST 2025"`, to consider 'I' susceptible, e.g., to return `"SI"` vs. `"R"` in [proportion_df()].
#' * **`"CLSI"`**, or any CLSI version such as `"CLSI 2025"`, to consider 'I' resistant, e.g., to return `"S"` vs. `"IR"` in [proportion_df()].
#' * **`NULL` or `FALSE`**, to keep S, I, and R separate. This is only possible in functions that return results per category: [count_df()], [proportion_df()], [sir_df()], [ggplot_sir()], [geom_sir()], [labels_sir_count()], and [bug_drug_combinations()]. Functions that return a single proportion or count, such as [susceptibility()], [count_resistant()], [antibiogram()], [wisca()], and [format()] on the result of [bug_drug_combinations()], require 'I' to be considered either susceptible or resistant, and return an error.
#'
#' Use [susceptibility()] and [resistance()] (or [count_susceptible()] and [count_resistant()]) to follow the guideline, or e.g. [proportion_SI()] and [proportion_R()] to be explicit regardless of the guideline.
#'
#' The `combine_SI` argument of the functions that return results per category, [antibiogram()], and [wisca()] is deprecated in favour of `guideline`. If set, it is followed literally and takes precedence over `guideline`.
#' @return Ordered [factor] with new class `sir`
#' @aliases sir
#' @export
#' @seealso [as.mic()], [as.disk()], [as.mo()]
#' @references
#' For interpretations of minimum inhibitory concentration (MIC) values and disk diffusion diameters:
#'
#' - **CLSI M39: Analysis and Presentation of Cumulative Antimicrobial Susceptibility Test Data**, `r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI")$guideline)))`, *Clinical and Laboratory Standards Institute* (CLSI). <https://clsi.org/standards/products/microbiology/documents/m39/>.
#' - **CLSI M100: Performance Standard for Antimicrobial Susceptibility Testing**, `r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI" & type != "animal")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI" & type != "animal")$guideline)))`, *Clinical and Laboratory Standards Institute* (CLSI). <https://clsi.org/shop/standards/m100/>.
#' - **CLSI VET01: Performance Standards for Antimicrobial Disk and Dilution Susceptibility Tests for Bacteria Isolated From Animals**, `r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI" & type == "animal")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI" & type == "animal")$guideline)))`, *Clinical and Laboratory Standards Institute* (CLSI). <https://clsi.org/standards/products/veterinary-medicine/documents/vet01/>.
###### TODO #317: - **CLSI VET09: Understanding Susceptibility Test Data as a Component of Antimicrobial Stewardship in Veterinary Settings**, `r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI" & type == "animal")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "CLSI" & type == "animal")$guideline)))`, *Clinical and Laboratory Standards Institute* (CLSI). <https://clsi.org/standards/products/veterinary-medicine/documents/vet09/>.
#' - **EUCAST Breakpoint tables for interpretation of MICs and zone diameters**, `r min(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "EUCAST")$guideline)))`-`r max(as.integer(gsub("[^0-9]", "", subset(AMR::clinical_breakpoints, guideline %like% "EUCAST")$guideline)))`, *European Committee on Antimicrobial Susceptibility Testing* (EUCAST). <https://www.eucast.org/bacteria/clinical-breakpoints-and-interpretation/clinical-breakpoint-tables/>.
#' - **WHONET** as a source for machine-reading the clinical breakpoints ([read more here](https://amr-for-r.org/reference/clinical_breakpoints.html#imported-from-whonet)), 1989-`r max(as.integer(gsub("[^0-9]", "", AMR::clinical_breakpoints$guideline)))`, *WHO Collaborating Centre for Surveillance of Antimicrobial Resistance*. <https://whonet.org/>.
#'
#' @inheritSection AMR Download Our Reference Data
#' @examples
#' example_isolates
#'
#' summary(example_isolates[, 1:10]) # see all SIR results at a glance
#'
#' # create some example data sets, with combined MIC values and disk zones
#' df_wide <- data.frame(
#'   microorganism = "Escherichia coli",
#'   amoxicillin = as.mic(8),
#'   cipro = as.mic(0.256),
#'   tobra = as.disk(16),
#'   genta = as.disk(18),
#'   ERY = "R"
#' )
#' df_long <- data.frame(
#'   bacteria = rep("Escherichia coli", 4),
#'   antibiotic = c("amoxicillin", "cipro", "tobra", "genta"),
#'   mics = as.mic(c(0.01, 1, 4, 8)),
#'   disks = as.disk(c(6, 10, 14, 18)),
#'   guideline = c("EUCAST 2021", "EUCAST 2022", "EUCAST 2023", "EUCAST 2024")
#' )
#' # and clean previous SIR interpretation logs
#' x <- sir_interpretation_history(clean = TRUE)
#'
#'
#' # For INTERPRETING disk diffusion and MIC values -----------------------
#'
#' # most basic application:
#' as.sir(df_wide)
#'
#' # return a 'logbook' about the results:
#' sir_interpretation_history()
#'
#' \donttest{
#'
#' ## Using dplyr -------------------------------------------------
#' if (require("dplyr")) {
#'   # approaches that all work without additional arguments:
#'   df_wide %>% mutate_if(is.mic, as.sir)
#'   df_wide %>% mutate_if(function(x) is.mic(x) | is.disk(x), as.sir)
#'   df_wide %>% mutate(across(where(is.mic), as.sir))
#'
#'   df_wide %>% mutate_at(vars(amoxicillin:tobra), as.sir)
#'   df_wide %>% mutate(across(amoxicillin:tobra, as.sir))
#'
#'   df_wide %>% mutate(across(aminopenicillins(), as.sir))
#'
#'   # approaches that all work with additional arguments:
#'   df_long %>%
#'     # given a certain data type, e.g. MIC values
#'     mutate_if(is.mic, as.sir,
#'       mo = "bacteria",
#'       ab = "antibiotic",
#'       guideline = "guideline"
#'     )
#'   df_long %>%
#'     mutate(across(
#'       where(is.mic),
#'       function(x) {
#'         as.sir(x,
#'           mo = "bacteria",
#'           ab = "antibiotic",
#'           guideline = "CLSI"
#'         )
#'       }
#'     ))
#'   df_wide %>%
#'     # given certain columns, e.g. from 'cipro' to 'genta'
#'     mutate_at(vars(cipro:genta), as.sir,
#'       mo = "bacteria",
#'       guideline = "CLSI"
#'     )
#'   df_wide %>%
#'     mutate(across(
#'       cipro:genta,
#'       function(x) {
#'         as.sir(x,
#'           mo = "bacteria",
#'           guideline = "CLSI"
#'         )
#'       }
#'     ))
#'
#'   # for veterinary breakpoints, add 'host':
#'   df_long$animal_species <- c("cats", "dogs", "horses", "cattle")
#'   df_long %>%
#'     # given a certain data type, e.g. MIC values
#'     mutate_if(is.mic, as.sir,
#'       mo = "bacteria",
#'       ab = "antibiotic",
#'       host = "animal_species",
#'       guideline = "CLSI"
#'     )
#'   df_long %>%
#'     mutate(across(
#'       where(is.mic),
#'       function(x) {
#'         as.sir(x,
#'           mo = "bacteria",
#'           ab = "antibiotic",
#'           host = "animal_species",
#'           guideline = "CLSI"
#'         )
#'       }
#'     ))
#'   df_wide %>%
#'     mutate_at(vars(cipro:genta), as.sir,
#'       mo = "bacteria",
#'       ab = "antibiotic",
#'       host = "animal_species",
#'       guideline = "CLSI"
#'     )
#'   df_wide %>%
#'     mutate(across(
#'       cipro:genta,
#'       function(x) {
#'         as.sir(x,
#'           mo = "bacteria",
#'           host = "animal_species",
#'           guideline = "CLSI"
#'         )
#'       }
#'     ))
#'
#'   # to include information about urinary tract infections (UTI)
#'   data.frame(
#'     mo = "E. coli",
#'     nitrofuratoin = c("<= 2", 32),
#'     from_the_bladder = c(TRUE, FALSE)
#'   ) %>%
#'     as.sir(uti = "from_the_bladder")
#'
#'   data.frame(
#'     mo = "E. coli",
#'     nitrofuratoin = c("<= 2", 32),
#'     specimen = c("urine", "blood")
#'   ) %>%
#'     as.sir() # automatically determines urine isolates
#'
#'   df_wide %>%
#'     mutate_at(vars(cipro:genta), as.sir, mo = "E. coli", uti = TRUE)
#' }
#'
#'
#' ## Using base R ------------------------------------------------
#'
#'
#' # for single values
#' as.sir(
#'   x = as.mic(2),
#'   mo = as.mo("S. pneumoniae"),
#'   ab = "AMP",
#'   guideline = "EUCAST"
#' )
#'
#' as.sir(
#'   x = as.disk(18),
#'   mo = "Strep pneu", # `mo` will be coerced with as.mo()
#'   ab = "ampicillin", # and `ab` with as.ab()
#'   guideline = "EUCAST"
#' )
#'
#'
#' # For CLEANING existing SIR values -------------------------------------
#'
#' as.sir(c("S", "SDD", "I", "R", "NI", "A", "B", "C"))
#' as.sir("<= 0.002; S") # will return "S"
#'
#' as.sir(c(1, 2, 3))
#' as.sir(c(1, 2, 3), S = 3, I = 2, R = 1)
#'
#' sir_data <- as.sir(c(rep("S", 474), rep("I", 36), rep("R", 370)))
#' is.sir(sir_data)
#' plot(sir_data) # for percentages
#' barplot(sir_data) # for frequencies
#'
#' # as common in R, you can use as.integer() to return factor indices:
#' as.integer(as.sir(c("S", "SDD", "I", "R", "NI", NA)))
#'
#' # but for computational use, as.double() will return 1 for S, 2 for I/SDD, and 3 for R:
#' as.double(as.sir(c("S", "SDD", "I", "R", "NI", NA)))
#'
#' # the dplyr way
#' if (require("dplyr")) {
#'   example_isolates %>%
#'     mutate_at(vars(PEN:RIF), as.sir)
#'   # same:
#'   example_isolates %>%
#'     as.sir(PEN:RIF)
#'
#'   # fastest way to transform all columns with already valid AMR results to class `sir`:
#'   example_isolates %>%
#'     mutate_if(is_sir_eligible, as.sir)
#'
#'   # since dplyr 1.0.0, this can also be the more impractical:
#'   # example_isolates %>%
#'   #   mutate(across(where(is_sir_eligible), as.sir))
#' }
#' }
as.sir <- function(x, ..., enforce_method = "auto") {
  meet_criteria(enforce_method, allow_class = "character", has_length = 1, is_in = c("auto", "mic", "disk"))
  if (enforce_method == "mic") {
    as.sir.mic(x, ...)
  } else if (enforce_method == "disk") {
    as.sir.disk(x, ...)
  } else {
    UseMethod("as.sir")
  }
}

as_sir_structure <- function(x,
                             guideline = NULL,
                             mo = NULL,
                             ab = NULL,
                             method = NULL,
                             ref_tbl = NULL,
                             ref_breakpoints = NULL) {
  structure(
    factor(as.character(unlist(unname(x))),
      levels = VALID_SIR_LEVELS,
      ordered = TRUE
    ),
    # TODO #170: store interpretation details as attributes
    # guideline = guideline,
    # mo = mo,
    # ab = ab,
    # method = method,
    # ref_tbl = ref_tbl,
    # ref_breakpoints = ref_breakpoints,
    class = c("sir", "ordered", "factor")
  )
}

#' @rdname as.sir
#' @details `NA_sir_` is a missing value of the new `sir` class, analogous to e.g. base \R's [`NA_character_`][base::NA].
#' @format NULL
#' @export
NA_sir_ <- as_sir_structure(NA_character_)

#' @rdname as.sir
#' @export
is.sir <- function(x) {
  if (identical(typeof(x), "list")) {
    unname(vapply(FUN.VALUE = logical(1), x, is.sir))
  } else {
    isTRUE(inherits(x, "sir"))
  }
}

#' @rdname as.sir
#' @export
is_sir_eligible <- function(x, threshold = 0.05) {
  meet_criteria(threshold, allow_class = "numeric", has_length = 1)

  if (identical(typeof(x), "list")) {
    # iterate this function over all columns
    return(unname(vapply(FUN.VALUE = logical(1), x, is_sir_eligible)))
  }

  stop_if(NCOL(x) > 1, "{.arg x} must be a one-dimensional vector.")
  if (any(c(
    "numeric",
    "integer",
    "mo",
    "ab",
    "Date",
    "POSIXt",
    "raw",
    "hms",
    "mic",
    "disk"
  )
  %in% class(x))) {
    # no transformation needed
    return(FALSE)
  } else if (!all(is.na(x)) && all(x %in% c(VALID_SIR_LEVELS, tolower(VALID_SIR_LEVELS), NA))) {
    return(TRUE)
  } else if (!all(is.na(x)) && !any(VALID_SIR_LEVELS %in% gsub("([SIR])\\1+", "\\1", gsub("[^A-Z]", "", toupper(unique(x[1:10000])), perl = TRUE), perl = TRUE), na.rm = TRUE)) {
    return(FALSE)
  } else {
    x <- x[!is.na(x) & !is.null(x) & !x %in% c("", "-", "NULL")]
    if (length(x) == 0) {
      # no other values than empty
      cur_col <- get_current_column()
      if (!is.null(cur_col)) {
        ab <- suppressWarnings(as.ab(cur_col, fast_mode = TRUE, info = FALSE))
        if (!is.na(ab)) {
          # this is a valid antibiotic drug code
          message_(
            "Column {.field ", font_bold(cur_col), "} is SIR eligible (despite only having empty values), since it seems to be ",
            ab_name(ab, language = NULL, tolower = TRUE), " (", ab, ")"
          )
          return(TRUE)
        }
      }
      # all values empty and no antibiotic col name - return FALSE
      return(FALSE)
    }
    # transform all values and see if it meets the set threshold
    checked <- suppressWarnings(as.sir(x))
    outcome <- sum(is.na(checked)) / length(x)
    outcome <= threshold
  }
}

#' @rdname as.sir
#' @export
#' @param S,I,R,NI,SDD,WT,NWT,NS A case-independent [regular expression][base::regex] to translate input to this result. This regular expression will be run *after* all non-letters and whitespaces are removed from the input.
#' @param info A [logical] to print information about the process, defaults to `TRUE` only in [interactive sessions][base::interactive()].
# extra param: warn (logical, to never throw a warning)
as.sir.default <- function(x,
                           S = "^(S|U|1)+$",
                           I = "^(I|2)+$",
                           R = "^(R|3)+$",
                           NI = "^(N|NI|V|4)+$",
                           SDD = "^(SDD|D|H|5)+$",
                           WT = "^(WT|6)+$",
                           NWT = "^(NWT|7)+$",
                           NS = "^(NS|8)+$",
                           info = interactive(),
                           ...) {
  meet_criteria(S, allow_class = c("character", "numeric", "integer", "factor"), has_length = 1)
  meet_criteria(I, allow_class = c("character", "numeric", "integer", "factor"), has_length = 1)
  meet_criteria(R, allow_class = c("character", "numeric", "integer", "factor"), has_length = 1)
  meet_criteria(NI, allow_class = c("character", "numeric", "integer", "factor"), has_length = 1)
  meet_criteria(SDD, allow_class = c("character", "numeric", "integer", "factor"), has_length = 1)
  meet_criteria(WT, allow_class = c("character", "numeric", "integer", "factor"), has_length = 1)
  meet_criteria(NWT, allow_class = c("character", "numeric", "integer", "factor"), has_length = 1)
  meet_criteria(NS, allow_class = c("character", "numeric", "integer", "factor"), has_length = 1)
  meet_criteria(info, allow_class = "logical", has_length = 1)
  if (inherits(x, "sir")) {
    return(as_sir_structure(x))
  }

  x.bak <- x
  x <- as.character(x) # this is needed to prevent the vctrs pkg from throwing an error

  lbls <- attr(x.bak, "labels", exact = TRUE)
  if (inherits(x.bak, c("numeric", "integer")) && all(x %in% c(1:3, NA)) && !is.null(lbls) && all(c("S", "I", "R") %in% names(lbls)) && all(c(1:3) %in% lbls)) {
    # support haven package for importing e.g., from SPSS - it adds the 'labels' attribute
    x[x.bak == 1] <- names(lbls[lbls == 1])
    x[x.bak == 2] <- names(lbls[lbls == 2])
    x[x.bak == 3] <- names(lbls[lbls == 3])
  } else if (!all(is.na(x)) && !identical(levels(x), VALID_SIR_LEVELS) && !all(x %in% c(VALID_SIR_LEVELS, NA))) {
    if (all(x %unlike% "(S|I|R)", na.rm = TRUE) && !all(x %in% c(1, 2, 3, 4, 5), na.rm = TRUE)) {
      # check if they are actually MICs or disks
      if (all_valid_mics(x) && !(all_valid_disks(x) && identical(x, tryCatch(floor(x), error = function(e) NULL)))) {
        warning_("in {.help [{.fun as.sir}](AMR::as.sir)}: input values were guessed to be MIC values - preferably transform them with {.help [{.fun as.mic}](AMR::as.mic)} before running {.help [{.fun as.sir}](AMR::as.sir)}.")
        return(as.sir(as.mic(x), ...))
      } else if (all_valid_disks(x)) {
        warning_("in {.help [{.fun as.sir}](AMR::as.sir)}: input values were guessed to be disk diffusion values - preferably transform them with {.help [{.fun as.disk}](AMR::as.disk)} before running {.help [{.fun as.sir}](AMR::as.sir)}.")
        return(as.sir(as.disk(x), ...))
      }
    }

    # trim leading and trailing spaces, new lines, etc.
    x <- trimws2(as.character(unlist(x)))
    x[x %in% c(NA, "", "-", "NULL")] <- NA_character_
    x.bak <- x

    na_before <- length(x[is.na(x)])

    # correct for translations
    trans_R <- unlist(TRANSLATIONS[
      which(TRANSLATIONS$pattern == "Resistant"),
      LANGUAGES_SUPPORTED[LANGUAGES_SUPPORTED %in% colnames(TRANSLATIONS)]
    ])
    trans_S <- unlist(TRANSLATIONS[
      which(TRANSLATIONS$pattern == "Susceptible"),
      LANGUAGES_SUPPORTED[LANGUAGES_SUPPORTED %in% colnames(TRANSLATIONS)]
    ])
    trans_I <- unlist(TRANSLATIONS[
      which(TRANSLATIONS$pattern %in% c("Incr. exposure", "Susceptible, incr. exp.", "Intermediate")),
      LANGUAGES_SUPPORTED[LANGUAGES_SUPPORTED %in% colnames(TRANSLATIONS)]
    ])
    x <- gsub(paste0(unique(trans_R[!is.na(trans_R)]), collapse = "|"), "R", x, ignore.case = TRUE)
    x <- gsub(paste0(unique(trans_S[!is.na(trans_S)]), collapse = "|"), "S", x, ignore.case = TRUE)
    x <- gsub(paste0(unique(trans_I[!is.na(trans_I)]), collapse = "|"), "I", x, ignore.case = TRUE)
    # replace all English textual input
    x[x %like% "([^a-z]|^)res(is(tant)?)?"] <- "R"
    x[x %like% "([^a-z]|^)sus(cep(tible)?)?"] <- "S"
    x[x %like% "not|non"] <- "NI"
    x[x %like% "([^a-z]|^)int(er(mediate)?)?|incr.*exp"] <- "I"
    x[x %like% "dose"] <- "SDD"
    mtch <- grepl(paste0("(", S, "|", I, "|", R, "|", NI, "|", SDD, "|", WT, "|", NWT, "|", NS, "|[A-Z]+)"), x, perl = TRUE)
    x[!mtch] <- ""
    x[mtch & x %unlike% "^[0-9+]$"] <- trimws2(gsub("[^\\p{L}]", "", x[mtch & x %unlike% "^[0-9+]$"], perl = TRUE)) # \p{L} is the Unicode category for all letters, including those with diacritics
    # apply regexes set by user
    x[x %like% S] <- "S"
    x[x %like% I] <- "I"
    x[x %like% R] <- "R"
    x[x %like% NI] <- "NI"
    x[x %like% SDD] <- "SDD"
    x[x %like% WT] <- "WT"
    x[x %like% NWT] <- "NWT"
    x[x %like% NS] <- "NS"
    x[!x %in% VALID_SIR_LEVELS] <- NA_character_
    na_after <- length(x[is.na(x) | x == ""])

    if (!isFALSE(list(...)$warn)) { # so as.sir(..., warn = FALSE) will never throw a warning
      if (all(x.bak %in% c(1:8), na.rm = TRUE) && message_not_thrown_before("as.sir", "numeric_interpretation", x, x.bak)) {
        out1 <- unique(x[x.bak == 1])
        out2 <- unique(x[x.bak == 2])
        out3 <- unique(x[x.bak == 3])
        out4 <- unique(x[x.bak == 4])
        out5 <- unique(x[x.bak == 5])
        out6 <- unique(x[x.bak == 6])
        out7 <- unique(x[x.bak == 7])
        out8 <- unique(x[x.bak == 8])
        out <- c(
          ifelse(length(out1) > 0, paste0("1 as \"", out1, "\""), NA_character_),
          ifelse(length(out2) > 0, paste0("2 as \"", out2, "\""), NA_character_),
          ifelse(length(out3) > 0, paste0("3 as \"", out3, "\""), NA_character_),
          ifelse(length(out4) > 0, paste0("4 as \"", out4, "\""), NA_character_),
          ifelse(length(out5) > 0, paste0("5 as \"", out5, "\""), NA_character_),
          ifelse(length(out6) > 0, paste0("6 as \"", out6, "\""), NA_character_),
          ifelse(length(out7) > 0, paste0("7 as \"", out7, "\""), NA_character_),
          ifelse(length(out8) > 0, paste0("8 as \"", out8, "\""), NA_character_)
        )
        message_("{.help [{.fun as.sir}](AMR::as.sir)}: Interpreting input value ", vector_and(out[!is.na(out)], quotes = FALSE, sort = FALSE))
      }

      if (na_before != na_after) {
        list_missing <- x.bak[is.na(x) & !is.na(x.bak) & x.bak != ""] %pm>%
          unique() %pm>%
          sort() %pm>%
          vector_and(quotes = TRUE)
        cur_col <- get_current_column()
        warning_("in {.help [{.fun as.sir}](AMR::as.sir)}: ", na_after - na_before, " result",
          ifelse(na_after - na_before > 1, "s", ""),
          ifelse(is.null(cur_col), "", paste0(" in column {.field ", font_bold(cur_col, collapse = NULL), "}")),
          " truncated (",
          round(((na_after - na_before) / length(x)) * 100),
          "%) that were invalid antimicrobial interpretations: ",
          list_missing,
          call = FALSE
        )
      }
    }
  }

  as_sir_structure(x)
}

#' @rdname as.sir
#' @export
as.sir.mic <- function(x,
                       mo = NULL,
                       ab = deparse(substitute(x)),
                       guideline = getOption("AMR_guideline", "EUCAST"),
                       uti = NULL,
                       capped_mic_handling = getOption("AMR_capped_mic_handling", "standard"),
                       as_wt_nwt = identical(breakpoint_type, "ECOFF"),
                       add_intrinsic_resistance = FALSE,
                       reference_data = AMR::clinical_breakpoints,
                       substitute_missing_r_breakpoint = getOption("AMR_substitute_missing_r_breakpoint", FALSE),
                       include_screening = getOption("AMR_include_screening", NULL),
                       include_PKPD = getOption("AMR_include_PKPD", TRUE),
                       breakpoint_type = getOption("AMR_breakpoint_type", "human"),
                       host = NULL,
                       language = get_AMR_locale(),
                       verbose = FALSE,
                       info = interactive(),
                       conserve_capped_values = NULL,
                       site = NULL,
                       ...) {
  as_sir_method(
    method_short = "mic",
    method_long = "MIC values",
    x = x,
    mo = mo,
    ab = ab,
    guideline = guideline,
    uti = uti,
    capped_mic_handling = capped_mic_handling,
    as_wt_nwt = as_wt_nwt,
    add_intrinsic_resistance = add_intrinsic_resistance,
    reference_data = reference_data,
    substitute_missing_r_breakpoint = substitute_missing_r_breakpoint,
    include_screening = include_screening,
    include_PKPD = include_PKPD,
    breakpoint_type = breakpoint_type,
    host = host,
    language = language,
    verbose = verbose,
    info = info,
    conserve_capped_values = conserve_capped_values,
    site = site,
    ...
  )
}

#' @rdname as.sir
#' @export
as.sir.disk <- function(x,
                        mo = NULL,
                        ab = deparse(substitute(x)),
                        guideline = getOption("AMR_guideline", "EUCAST"),
                        uti = NULL,
                        as_wt_nwt = identical(breakpoint_type, "ECOFF"),
                        add_intrinsic_resistance = FALSE,
                        reference_data = AMR::clinical_breakpoints,
                        substitute_missing_r_breakpoint = getOption("AMR_substitute_missing_r_breakpoint", FALSE),
                        include_screening = getOption("AMR_include_screening", NULL),
                        include_PKPD = getOption("AMR_include_PKPD", TRUE),
                        breakpoint_type = getOption("AMR_breakpoint_type", "human"),
                        host = NULL,
                        language = get_AMR_locale(),
                        verbose = FALSE,
                        info = interactive(),
                        site = NULL,
                        ...) {
  as_sir_method(
    method_short = "disk",
    method_long = "disk diffusion zones",
    x = x,
    mo = mo,
    ab = ab,
    guideline = guideline,
    uti = uti,
    capped_mic_handling = "standard", # will be ignored for non-MIC anyway
    as_wt_nwt = as_wt_nwt,
    add_intrinsic_resistance = add_intrinsic_resistance,
    reference_data = reference_data,
    substitute_missing_r_breakpoint = substitute_missing_r_breakpoint,
    include_screening = include_screening,
    include_PKPD = include_PKPD,
    breakpoint_type = breakpoint_type,
    host = host,
    language = language,
    verbose = verbose,
    info = info,
    site = site,
    ...
  )
}

#' @rdname as.sir
#' @param parallel A [logical] to indicate if parallel computing must be used, defaults to `FALSE`. Requires the [`future.apply`][future.apply::future_lapply()] package. **A non-sequential [future::plan()] must already be active before setting `parallel = TRUE`** — for example, `future::plan(future::multisession)`. An error is thrown if `parallel = TRUE` is used without a plan set by the user. Parallelism distributes columns (and optionally row batches) across workers; it is most beneficial when there are many antibiotic columns and a large number of rows.
#' @export
as.sir.data.frame <- function(x,
                              ...,
                              col_mo = NULL,
                              guideline = getOption("AMR_guideline", "EUCAST"),
                              uti = NULL,
                              capped_mic_handling = getOption("AMR_capped_mic_handling", "standard"),
                              as_wt_nwt = identical(breakpoint_type, "ECOFF"),
                              add_intrinsic_resistance = FALSE,
                              reference_data = AMR::clinical_breakpoints,
                              substitute_missing_r_breakpoint = getOption("AMR_substitute_missing_r_breakpoint", FALSE),
                              include_screening = getOption("AMR_include_screening", NULL),
                              include_PKPD = getOption("AMR_include_PKPD", TRUE),
                              breakpoint_type = getOption("AMR_breakpoint_type", "human"),
                              host = NULL,
                              language = get_AMR_locale(),
                              verbose = FALSE,
                              info = interactive(),
                              parallel = FALSE,
                              conserve_capped_values = NULL,
                              site = NULL) {
  meet_criteria(x, allow_class = "data.frame") # will also check for dimensions > 0
  meet_criteria(col_mo, allow_class = "character", is_in = colnames(x), allow_NULL = TRUE)
  meet_criteria(guideline, allow_class = "character")
  meet_criteria(uti, allow_class = c("logical", "character"), allow_NULL = TRUE, allow_NA = TRUE)
  meet_criteria(capped_mic_handling, allow_class = "character", has_length = 1, is_in = c("none", "conservative", "standard", "lenient"))
  meet_criteria(as_wt_nwt, allow_class = "logical", has_length = 1)
  meet_criteria(add_intrinsic_resistance, allow_class = "logical", has_length = 1)
  meet_criteria(reference_data, allow_class = "data.frame")
  meet_criteria(substitute_missing_r_breakpoint, allow_class = "logical", has_length = 1)
  meet_criteria(include_screening, allow_class = "logical", has_length = 1, allow_NULL = TRUE)
  meet_criteria(include_PKPD, allow_class = "logical", has_length = 1)
  meet_criteria(breakpoint_type, allow_class = "character", is_in = reference_data$type, has_length = 1)
  meet_criteria(host, allow_class = c("character", "factor"), allow_NULL = TRUE, allow_NA = TRUE)
  language <- validate_language(language)
  meet_criteria(verbose, allow_class = "logical", has_length = 1)
  meet_criteria(info, allow_class = "logical", has_length = 1)
  meet_criteria(parallel, allow_class = "logical", has_length = 1)
  x.bak <- x

  if (isTRUE(info) && message_not_thrown_before("as.sir", "sir_interpretation_history")) {
    message_("Run {.help [{.fun sir_interpretation_history}](AMR::sir_interpretation_history)} afterwards to retrieve a logbook with all details of the breakpoint interpretations.\n\n")
  }

  if (tryCatch(length(list(...)) > 0, error = function(e) TRUE)) {
    sel <- colnames(pm_select(x, ...))
  } else {
    sel <- colnames(x)
  }
  if (!is.null(col_mo)) {
    sel <- sel[sel != col_mo]
  }

  for (i in seq_len(ncol(x))) {
    # don't keep factors, overwriting them is hard
    if (is.factor(x[, i, drop = TRUE])) {
      x[, i] <- as.character(x[, i, drop = TRUE])
    }
  }

  # -- MO
  col_mo.bak <- col_mo
  if (is.null(col_mo)) {
    col_mo <- search_type_in_df(x = x, type = "mo", info = info)
  }

  # -- host
  if (missing(breakpoint_type) && any(host %in% clinical_breakpoints$host[!clinical_breakpoints$host %in% c("human", "ECOFF")], na.rm = TRUE)) {
    if (isTRUE(info)) message_("Assuming {.code breakpoint_type = \"animal\"} since {.arg host} contains animal species.")
    breakpoint_type <- "animal"
  } else if (any(!suppressMessages(convert_host(host, lang = language)) %in% c("human", "ECOFF"), na.rm = TRUE)) {
    if (isTRUE(info)) message_("Assuming {.code breakpoint_type = \"animal\"}.")
    breakpoint_type <- "animal"
  }
  if (breakpoint_type == "animal") {
    if (is.null(host)) {
      host <- search_type_in_df(x = x, type = "host", add_col_prefix = FALSE, info = info)
    } else if (length(host) == 1 && as.character(host) %in% colnames(x)) {
      host <- x[[as.character(host)]]
    }
  } else {
    host <- breakpoint_type
  }

  # -- UTIs
  col_uti <- uti
  if (is.null(col_uti)) {
    col_uti <- search_type_in_df(x = x, type = "uti", add_col_prefix = FALSE, info = info)
  }
  if (!is.null(col_uti)) {
    if (is.logical(col_uti)) {
      # already a logical vector as input
      if (length(col_uti) == 1) {
        uti <- rep(col_uti, NROW(x))
      } else {
        uti <- col_uti
      }
    } else {
      # column found, transform to logical
      stop_if(
        length(col_uti) != 1 | !col_uti %in% colnames(x),
        "argument {.arg uti} must be a [logical] vector, or must be a single column name of {.arg x}"
      )
      uti <- as.logical(x[, col_uti, drop = TRUE])
    }
  } else {
    # col_uti is still NULL - look for specimen column and make logicals of the urines
    col_specimen <- suppressMessages(search_type_in_df(x = x, type = "specimen", info = info))
    if (!is.null(col_specimen)) {
      uti <- x[, col_specimen, drop = TRUE] %like% "urin"
      col_values <- sort(unique(x[uti, col_specimen, drop = TRUE]))
      if (length(col_values) > 1) {
        plural <- c("s", "", "")
      } else {
        plural <- c("", "s", "a ")
      }
      if (isTRUE(info)) {
        message_(
          "Assuming value", plural[1], " ",
          vector_and(col_values, quotes = TRUE),
          " in column ", paste0("{.field ", font_bold(col_specimen), "}"), " reflect", plural[2], " ", plural[3], "urinary tract infection", plural[1],
          ".\n  Use `as.sir(uti = FALSE)` to prevent this."
        )
      }
    } else {
      # no data about UTI's found
      uti <- NULL
    }
  }

  # -- sites
  col_site <- NULL
  if (is.character(site) && length(site) == 1 && site %in% colnames(x)) {
    col_site <- site
    site <- as.character(x[, col_site, drop = TRUE])
  } else if (!is.null(site) && !length(site) %in% c(1, nrow(x))) {
    stop_("argument {.arg site} must be of length 1, of length `nrow(x)`, or a single column name of {.arg x}")
  }

  i <- 0
  ab_cols <- colnames(x)[vapply(FUN.VALUE = logical(1), x, function(y) {
    i <<- i + 1
    ab <- colnames(x)[i]
    if (!is.null(col_mo) && ab == col_mo) {
      return(FALSE)
    }
    if (!is.null(col_uti) && ab == col_uti) {
      return(FALSE)
    }
    if (!is.null(col_site) && ab == col_site) {
      return(FALSE)
    }
    if (length(sel) == 0 || (length(sel) > 0 && ab %in% sel)) {
      # columns already carrying an AMR class are always included
      y_bak <- x.bak[, ab, drop = TRUE]
      if (is.mic(y_bak) || is.disk(y_bak) || is.sir(y_bak)) {
        return(TRUE)
      }
      ab_coerced <- suppressWarnings(as.ab(ab, info = FALSE))
      if (is.na(ab_coerced) || (length(sel) > 0 & !ab %in% sel)) {
        # not even a valid AB code
        return(FALSE)
      }
      # Name matches an antibiotic; also verify column content resembles AMR
      # data. This prevents false positives on metadata columns whose names
      # happen to match a drug code (e.g. 'patient' -> OXY, 'ward' -> PRU).
      # Note: all_valid_disks() is intentionally avoided here because it strips
      # non-numeric characters (as.disk("Pt_1") == 1), accepting patient IDs.
      y_char <- tryCatch(as.character(y), error = function(e) character(0))
      y_valid <- y_char[!is.na(y_char) & nzchar(trimws(y_char))]
      if (length(y_valid) == 0L) {
        return(FALSE)
      }
      y_numeric <- suppressWarnings(as.numeric(y_valid))
      all_valid_mics(y) ||
        all(!is.na(y_numeric)) ||
        any(y_valid %in% c("S", "SDD", "I", "R", "NI"))
    } else {
      return(FALSE)
    }
  })]

  stop_if(
    length(ab_cols) == 0,
    "no columns with MIC values, disk zones or antibiotic column names found in this data set. Use {.help [{.fun as.mic}](AMR::as.mic)} or {.help [{.fun as.disk}](AMR::as.disk)} to transform antimicrobial columns."
  )
  # set type per column
  types <- character(length(ab_cols))
  types[vapply(FUN.VALUE = logical(1), x.bak[, ab_cols, drop = FALSE], is.disk)] <- "disk"
  types[vapply(FUN.VALUE = logical(1), x.bak[, ab_cols, drop = FALSE], is.mic)] <- "mic"
  types[types == "" & vapply(FUN.VALUE = logical(1), x[, ab_cols, drop = FALSE], all_valid_disks)] <- "disk"
  types[types == "" & vapply(FUN.VALUE = logical(1), x[, ab_cols, drop = FALSE], all_valid_mics)] <- "mic"
  types[types == ""] <- "sir"
  if (any(types %in% c("mic", "disk"), na.rm = TRUE)) {
    # now we need an mo column
    stop_if(is.null(col_mo), "{.arg col_mo} must be set")
    # if not null, we already found it, now find again so a message will show
    if (is.null(col_mo.bak)) {
      col_mo <- search_type_in_df(x = x, type = "mo", info = info)
    }
    x_mo <- as.mo(x[, col_mo, drop = TRUE], info = info)
  }

  # set up parallel computing
  if (requireNamespace("future.apply", quietly = TRUE) && !inherits(future::plan(), "sequential")) {
    if (isFALSE(parallel)) {
      message_("Assuming {.code parallel = TRUE} since parallel computing has been set up using the {.pkg future} package before. Set {.help [{.fun plan}](future::plan)} to sequential to prevent this.")
    }
    parallel <- TRUE
  }
  if (isTRUE(parallel)) {
    stop_ifnot(
      requireNamespace("future.apply", quietly = TRUE),
      "Setting {.code parallel = TRUE} requires the {.pkg future.apply} package.\n",
      "Install it with {.code install.packages(\"future.apply\")}."
    )
    stop_if(inherits(future::plan(), "sequential"),
      "Setting {.code parallel = TRUE} requires a non-sequential {.help [{.fun future::plan}](future::plan)} to be active.\n",
      "For your system, you could first run: {.code library(future); ",
      ifelse(.Platform$OS.type == "windows" || in_rstudio(),
        "plan(multisession)",
        "plan(multicore)"
      ),
      "}",
      call = FALSE
    )

    n_workers <- future::nbrOfWorkers()
    n_cores <- min(n_workers, length(ab_cols))
  } else {
    n_workers <- 1L
    n_cores <- 1L
  }

  # In parallel mode suppress per-column messages: workers print simultaneously and
  # their output would be interleaved on the console.
  is_parallel_run <- isTRUE(parallel) && n_cores > 1 && length(ab_cols) > 1
  effective_info <- if (is_parallel_run) FALSE else info

  # Row-batch mode: when n_cols < n_workers we would leave workers idle under plain
  # column-parallel dispatch.  Instead we split rows into pieces so every worker
  # gets work.  pieces_per_col = ceil(n_workers / n_cols) gives ~n_workers jobs
  # total; each job processes one column on one row slice, which also reduces
  # per-worker memory pressure (smaller breakpoints search space).
  if (is_parallel_run && length(ab_cols) < n_workers) {
    pieces_per_col <- ceiling(n_workers / length(ab_cols))
  } else {
    pieces_per_col <- 1L
  }

  run_as_sir_column <- function(i, rows = NULL) {
    # Always resolve AMR_env from the package namespace so workers get the live
    # environment rather than a stale serialised copy from the closure.
    .amr_env <- get("AMR_env", envir = asNamespace("AMR"), inherits = FALSE)
    # In parallel mode each worker has its own copy of the history; record the
    # current length so we capture only the rows added by this as.sir() call.
    if (is_parallel_run) pre_log_n <- NROW(.amr_env$sir_interpretation_history)

    ab_col <- ab_cols[i]
    out <- list(result = NULL, log = NULL)

    # row subsetting: NULL means all rows (column-mode), otherwise row-batch mode
    row_idx <- if (is.null(rows)) seq_len(nrow(x)) else rows

    if (types[i] == "mic") {
      result <- as.sir(
        as.mic(as.character(x[row_idx, ab_col, drop = TRUE])),
        mo = x_mo[row_idx],
        mo.bak = x[row_idx, col_mo, drop = TRUE],
        ab = ab_col,
        guideline = guideline,
        uti = if (length(uti) > 1L) uti[row_idx] else uti,
        site = if (length(site) > 1L) site[row_idx] else site,
        capped_mic_handling = capped_mic_handling,
        as_wt_nwt = as_wt_nwt,
        add_intrinsic_resistance = add_intrinsic_resistance,
        reference_data = reference_data,
        substitute_missing_r_breakpoint = substitute_missing_r_breakpoint,
        include_screening = include_screening,
        include_PKPD = include_PKPD,
        breakpoint_type = breakpoint_type,
        host = if (length(host) > 1L) host[row_idx] else host,
        verbose = verbose,
        info = effective_info,
        conserve_capped_values = conserve_capped_values,
        is_data.frame = TRUE
      )
      out$result <- result
      if (is_parallel_run) {
        full_log <- .amr_env$sir_interpretation_history
        out$log <- if (pre_log_n < NROW(full_log)) {
          full_log[seq.int(pre_log_n + 1L, NROW(full_log)), , drop = FALSE]
        } else {
          full_log[0L, , drop = FALSE]
        }
      } else {
        out$log <- .amr_env$sir_interpretation_history
        .amr_env$sir_interpretation_history <- .amr_env$sir_interpretation_history[0L, , drop = FALSE]
      }
      return(out)
    } else if (types[i] == "disk") {
      result <- as.sir(
        as.disk(as.character(x[row_idx, ab_col, drop = TRUE])),
        mo = x_mo[row_idx],
        mo.bak = x[row_idx, col_mo, drop = TRUE],
        ab = ab_col,
        guideline = guideline,
        uti = if (length(uti) > 1L) uti[row_idx] else uti,
        site = if (length(site) > 1L) site[row_idx] else site,
        as_wt_nwt = as_wt_nwt,
        add_intrinsic_resistance = add_intrinsic_resistance,
        reference_data = reference_data,
        substitute_missing_r_breakpoint = substitute_missing_r_breakpoint,
        include_screening = include_screening,
        include_PKPD = include_PKPD,
        breakpoint_type = breakpoint_type,
        host = if (length(host) > 1L) host[row_idx] else host,
        verbose = verbose,
        info = effective_info,
        is_data.frame = TRUE
      )
      out$result <- result
      if (is_parallel_run) {
        full_log <- .amr_env$sir_interpretation_history
        out$log <- if (pre_log_n < NROW(full_log)) {
          full_log[seq.int(pre_log_n + 1L, NROW(full_log)), , drop = FALSE]
        } else {
          full_log[0L, , drop = FALSE]
        }
      } else {
        out$log <- .amr_env$sir_interpretation_history
        .amr_env$sir_interpretation_history <- .amr_env$sir_interpretation_history[0L, , drop = FALSE]
      }
      return(out)
    } else if (types[i] == "sir") {
      ab <- ab_col
      ab_coerced <- suppressWarnings(as.ab(ab, info = FALSE))
      show_message <- FALSE
      if (!all(x[row_idx, ab, drop = TRUE] %in% c(VALID_SIR_LEVELS, NA), na.rm = TRUE)) {
        show_message <- TRUE
        if (isTRUE(effective_info)) {
          message_("\u00a0\u00a0", .amr_env$bullet_icon, " Cleaning values in column ", paste0("{.field ", font_bold(ab), "}"), " (",
            ifelse(ab_coerced != toupper(ab), paste0(ab_coerced, ", "), ""),
            ab_name(ab_coerced, tolower = TRUE, info = effective_info), ")... ",
            appendLF = FALSE,
            as_note = FALSE
          )
        }
      } else if (!is.sir(x.bak[, ab, drop = TRUE])) {
        show_message <- TRUE
        if (isTRUE(effective_info)) {
          message_("\u00a0\u00a0", .amr_env$bullet_icon, " Assigning class {.cls sir} to already clean column ", paste0("{.field ", font_bold(ab), "}"), " (",
            ifelse(ab_coerced != toupper(ab), paste0(ab_coerced, ", "), ""),
            ab_name(ab_coerced, tolower = TRUE, language = NULL, info = effective_info), ")... ",
            appendLF = FALSE,
            as_note = FALSE
          )
        }
      }
      result <- as.sir(as.character(x[row_idx, ab, drop = TRUE]))
      if (show_message == TRUE && isTRUE(effective_info)) {
        message_(font_green_bg("\u00a0OK\u00a0"), as_note = FALSE)
      }
      out$result <- result
      out$log <- NULL
      return(out)
    }

    return(out)
  }

  if (is_parallel_run) {
    if (isTRUE(info)) {
      message_(as_note = FALSE)
      if (pieces_per_col > 1L) {
        message_("Running in parallel mode using ", n_cores, " workers, on columns ", vector_and(paste0("{.field ", font_bold(ab_cols, collapse = NULL), "}"), quotes = FALSE, sort = FALSE), " (", pieces_per_col, " row slices per column)...", as_note = FALSE, appendLF = FALSE)
      } else {
        message_("Running in parallel mode using ", n_cores, " workers, on columns ", vector_and(paste0("{.field ", font_bold(ab_cols, collapse = NULL), "}"), quotes = FALSE, sort = FALSE), "...", as_note = FALSE, appendLF = FALSE)
      }
    }
    if (pieces_per_col > 1L) {
      # Row-batch mode: build (col, row_slice) job pairs so all workers stay active
      row_cuts <- unique(round(seq(0, nrow(x), length.out = pieces_per_col + 1L)))
      row_ranges <- lapply(seq_len(length(row_cuts) - 1L), function(p) {
        seq.int(row_cuts[p] + 1L, row_cuts[p + 1L])
      })
      jobs <- do.call(c, lapply(seq_along(ab_cols), function(ci) {
        lapply(seq_along(row_ranges), function(p) list(col = ci, rows = row_ranges[[p]]))
      }))
      flat <- future.apply::future_lapply(jobs, function(job) {
        run_as_sir_column(job$col, job$rows)
      }, future.seed = TRUE)
      # Reassemble: for each column concatenate row pieces in order
      result_list <- lapply(seq_along(ab_cols), function(ci) {
        pieces <- flat[vapply(jobs, function(j) j$col == ci, logical(1L))]
        list(
          result = as.sir(do.call(c, lapply(pieces, function(p) as.character(p$result)))),
          log = {
            logs <- Filter(Negate(is.null), lapply(pieces, function(p) p$log))
            if (length(logs) > 0L) do.call(rbind_AMR, logs) else NULL
          }
        )
      })
    } else {
      # Column-parallel mode: one job per antibiotic column
      result_list <- future.apply::future_lapply(seq_along(ab_cols), run_as_sir_column, future.seed = TRUE)
    }
    if (isTRUE(info)) {
      message_(font_green_bg("\u00a0DONE\u00a0"), as_note = FALSE)
      message_(as_note = FALSE)
      message_("Run {.help [{.fun sir_interpretation_history}](AMR::sir_interpretation_history)} to retrieve a logbook with all details of the breakpoint interpretations.")
    }
  } else {
    # sequential mode (non-parallel)
    if (isTRUE(info) && n_cores > 1 && NROW(x) * NCOL(x) > 10000) {
      suggest <- ifelse(.Platform$OS.type == "windows" || in_rstudio(),
        "plan(multisession)",
        "plan(multicore)"
      )
      message_(as_note = FALSE)
      if (requireNamespace("future.apply", quietly = TRUE)) {
        message_("Running in sequential mode. To speed up processing, set a parallel {.help [{.fun future::plan}](future::plan)} such as {.code ", suggest, "}.")
      } else {
        message_("Running in sequential mode. To speed up processing, install the {.pkg future.apply} package and then set {.code parallel = TRUE}.\n")
      }
    }
    # this will contain a progress bar already
    result_list <- lapply(seq_along(ab_cols), run_as_sir_column)
  }

  # bind results back to x
  for (i in seq_along(ab_cols)) {
    x[, ab_cols[i]] <- result_list[[i]]$result
  }

  # combine all sir_interpretation_history
  sir_logs_all <- lapply(result_list, function(x) x$log)
  sir_logs_all <- Filter(Negate(is.null), sir_logs_all) # remove NULLs early
  if (length(sir_logs_all) > 0) {
    sir_logs_all <- do.call(rbind_AMR, sir_logs_all)
    AMR_env$sir_interpretation_history <- rbind_AMR(AMR_env$sir_interpretation_history, sir_logs_all)
  }

  x
}

get_guideline <- function(guideline, reference_data) {
  if (!identical(reference_data, AMR::clinical_breakpoints)) {
    return(guideline)
  }
  guideline_param <- trimws2(toupper(guideline))
  # only the unique guidelines are needed, which is much faster than subsetting the whole table
  guidelines_available <- unique(reference_data$guideline)
  latest_clsi <- rev(sort(guidelines_available[guidelines_available %like% "CLSI"]))[1L]
  latest_eucast <- rev(sort(guidelines_available[guidelines_available %like% "EUCAST"]))[1L]
  guideline_param[guideline_param == "CLSI"] <- latest_clsi
  guideline_param[guideline_param == "EUCAST"] <- latest_eucast
  # like 'EUCAST2020', should be 'EUCAST 2020'
  guideline_param[guideline_param %unlike% " "] <- gsub("([a-z]+)([0-9]+)", "\\1 \\2", guideline_param[guideline_param %unlike% " "], ignore.case = TRUE)

  stop_ifnot(guideline_param %in% reference_data$guideline,
    "invalid guideline: {.val ", guideline,
    "}.\nValid guidelines are: ", vector_and(reference_data$guideline, reverse = TRUE),
    call = FALSE
  )

  guideline_param
}

convert_host <- function(x, lang = NULL) {
  x <- gsub("[^a-zA-Z ]", "", trimws2(tolower(as.character(x))), perl = TRUE)
  x_out <- rep(NA_character_, length(x))
  x_out[trimws2(tolower(x)) == "human"] <- "human"
  x_out[trimws2(tolower(x)) == "ecoff"] <- "ecoff"

  # Veterinary breakpoints - matching clinical_breakpoints$host (type == "animal")
  x_out[is.na(x_out) & (x == "CAN" | x %like% "dog|canine|Canis lupus" | x %like% translate_AMR("dog|dogs|canine", lang))] <- "dogs"
  x_out[is.na(x_out) & (x == "BOV" | x %like% "cattle|bovine|Bos taurus" | x %like% translate_AMR("cattle|bovine", lang))] <- "cattle"
  x_out[is.na(x_out) & (x == "POR" | x %like% "swine|suida(e)?|Sus scrofa" | x %like% translate_AMR("swine|swines|porcine", lang))] <- "swine"
  x_out[is.na(x_out) & (x == "FEL" | x %like% "cat|feline|Felis catus" | x %like% translate_AMR("cat|cats|feline", lang))] <- "cats"
  x_out[is.na(x_out) & (x == "EQU" | x %like% "horse|equine|Equus ferus" | x %like% translate_AMR("horse|horses|equine", lang))] <- "horse"
  x_out[is.na(x_out) & (x == "POUL" | x == "AVI" | x %like% "bird|chicken|poultry|avia|Gallus gallus" | x %like% translate_AMR("bird|birds|poultry", lang))] <- "poultry"
  x_out[is.na(x_out) & (x == "AMP" | x %like% "amphibian|frog|toad" | x %like% translate_AMR("amphibian|frog|toad", lang))] <- "amphibian"

  # Additional animals (not necessarily present in guidelines)
  x_out[is.na(x_out) & (x == "CAM" | x %like% "camel|camelid|Camelus dromedarius" | x %like% translate_AMR("camel|camels|camelid", lang))] <- "camels"
  x_out[is.na(x_out) & (x == "CER" | x %like% "deer|cervine|Cervidae" | x %like% translate_AMR("deer|deers|cervine", lang))] <- "deer"
  x_out[is.na(x_out) & (x == "EQU" | x %like% "donkey|asinine|Equus africanus" | x %like% translate_AMR("donkey|donkeys|asinine", lang))] <- "donkeys"
  x_out[is.na(x_out) & (x == "ROD" | x %like% "ferret|musteline|Mustela putorius" | x %like% translate_AMR("ferret|ferrets|musteline", lang))] <- "ferrets"
  x_out[is.na(x_out) & (x == "CAP" | x %like% "goat|caprine|Capra aegagrus" | x %like% translate_AMR("goat|goats|caprine", lang))] <- "goats"
  x_out[is.na(x_out) & (x == "LAG" | x %like% "rabbit|leporine|Oryctolagus cuniculus" | x %like% translate_AMR("rabbit|rabbits|leporine", lang))] <- "rabbits"
  x_out[is.na(x_out) & (x == "ROD" | x %like% "guinea pig|caviine|Cavia porcellus" | x %like% translate_AMR("guinea pig|guinea pigs|caviine", lang))] <- "guinea pigs"
  x_out[is.na(x_out) & (x == "ROD" | x %like% "hamster|cricetine|Cricetinae" | x %like% translate_AMR("hamster|hamsters|cricetine", lang))] <- "hamsters"
  x_out[is.na(x_out) & (x == "PRI" | x %like% "monkey|simian|Simia" | x %like% translate_AMR("monkey|monkeys|simian", lang))] <- "monkeys"
  x_out[is.na(x_out) & (x == "ROD" | x %like% "mouse|murine|Mus musculus" | x %like% translate_AMR("mouse|mice|murine", lang))] <- "mice"
  x_out[is.na(x_out) & (x == "POR" | x %like% "pig|porcine|Sus scrofa" | x %like% translate_AMR("pig|pigs|porcine", lang))] <- "pigs"
  x_out[is.na(x_out) & (x == "ROD" | x %like% "rat|ratine|Rattus" | x %like% translate_AMR("rat|rats|ratine", lang))] <- "rats"
  x_out[is.na(x_out) & (x == "OVI" | x %like% "sheep|ovine|Ovis aries" | x %like% translate_AMR("sheep|sheeps|ovine", lang))] <- "sheep"
  x_out[is.na(x_out) & (x == "REP" | x %like% "snake|serpentine|Serpentes" | x %like% translate_AMR("snake|snakes|serpentine", lang))] <- "snakes"
  x_out[is.na(x_out) & (x == "AVI" | x %like% "turkey|meleagrine|Meleagris gallopavo" | x %like% translate_AMR("turkey|turkeys|meleagrine", lang))] <- "turkey"
  x_out[is.na(x_out) & (x == "CET" | x %like% "cetacean|whale|dolphin|porpoise" | x %like% translate_AMR("cetacean|whale|dolphin|porpoise", lang))] <- "cetacean"
  x_out[is.na(x_out) & (x == "PIN" | x %like% "pinniped|seal|sea lion|walrus" | x %like% translate_AMR("pinniped|seal|sea lion|walrus", lang))] <- "pinniped"
  x_out[is.na(x_out) & (x == "PAC" | x %like% "pachyderm|elephant|hippopotamus|rhino" | x %like% translate_AMR("pachyderm|elephant|hippopotamus|rhino", lang))] <- "pachyderm"
  x_out[is.na(x_out) & (x == "MAR" | x %like% "marsupial|kangaroo|koala" | x %like% translate_AMR("marsupial|kangaroo|koala", lang))] <- "marsupial"

  # Standardise label for ECOFFs
  x_out[x_out == "ecoff"] <- "ECOFF"
  x_out
}

# Sites in clinical_breakpoints and in the `site` argument, from most to least systemic. A breakpoint for topical use is only used with `site = "topical"`, and then only such breakpoints are used (#347), so "topical" is never compared with the other sites. Every value in the `site` column consists of one or more of these, see sir_site_tokens(). A breakpoint without a site takes the same position as "other": both mean any site that is not listed next to it. That single position gives both meanings: below "meningitis", as "other" then means non-meningitis, and above "uti", as "other" then means non-UTI.
SIR_SITE_ORDER <- c("systemic", "iv", "meningitis", "endocarditis", "pneumonia", "mastitis", "respiratory", "metritis", "genital", "intestinal", "other", "non-meningitis", "non-endocarditis", "non-pneumonia", "extraintestinal", "soft tissue", "skin", "wounds", "inhaled", "oral", "prophylaxis", "uti", "screen", "topical", "decolonisation")

# all notations in the `site` column of clinical_breakpoints and of the `site` argument
SIR_SITE_PATTERNS <- c(
  systemic = "systemic( infections)?",
  iv = "(iv|intravenous|parenteral)",
  meningitis = "meningitis",
  endocarditis = "endocarditis",
  pneumonia = "((community-acquired )?pneumonia)",
  mastitis = "(mastitis|mammary gland)",
  respiratory = "respiratory",
  metritis = "metritis",
  genital = "genital",
  intestinal = "intestinal",
  other = "other( infections)?",
  `non-meningitis` = "non-meningitis",
  `non-endocarditis` = "non-endocarditis",
  `non-pneumonia` = "non-pneumonia",
  extraintestinal = "extraintestinal",
  `soft tissue` = "soft tissue",
  skin = "skin",
  wounds = "(wounds?|abscess(es)?)",
  inhaled = "inhaled",
  oral = "oral",
  prophylaxis = "prophylaxis",
  uti = "(uti|urine|(uncomplicated )?urinary tract infection|infections originating from the urinary tract)",
  topical = "topical",
  decolonisation = "(nasal )?(decoloni[sz]ation|decontamination)",
  screen = "screen"
)
# sites of which one is part of the other, or which are hard to tell apart, and so do not contradict each other
SIR_SITE_RELATED <- list(c("pneumonia", "respiratory"), c("metritis", "genital"), c("soft tissue", "skin", "wounds"))
# parts of the `site` column that do not say anything about where a breakpoint applies
SIR_SITE_NOT_A_SITE <- c("liposomal", "investigational agent")

sir_site_parts <- function(x) {
  if (is.na(x)) {
    return(character(0))
  }
  trimws(strsplit(tolower(as.character(x)), ",", fixed = TRUE)[[1]])
}

sir_site_tokens <- function(x) {
  parts <- sir_site_parts(x)
  names(SIR_SITE_PATTERNS)[vapply(SIR_SITE_PATTERNS, function(p) any(grepl(paste0("^", p, "$"), parts)), logical(1))]
}

# the values that the `site` argument accepts, in lower case: the fixed codes, and every part of the sites in clinical_breakpoints, e.g., "intravenous" or "uncomplicated urinary tract infection"
sir_site_accepted <- function() {
  sites <- AMR::clinical_breakpoints$site
  unique(c(setdiff(names(SIR_SITE_PATTERNS), "screen"), sir_site_parts(paste(unique(sites[!is.na(sites)]), collapse = ","))))
}

# for the `site` argument: returns the codes per element, as one string, and does not accept anything unknown (case-insensitive)
sir_site_normalise <- function(x) {
  x <- as.character(x)
  unique_x <- unique(x)
  accepted <- NULL
  normalised <- vapply(unique_x, function(value) {
    if (is.na(value)) {
      return(NA_character_)
    }
    if (is.null(accepted)) {
      accepted <<- sir_site_accepted()
    }
    tokens <- sir_site_tokens(value)
    unknown <- setdiff(sir_site_parts(value), accepted)
    if (length(unknown) > 0 || length(tokens) == 0) {
      stop_("Unknown value in {.arg site}: ", vector_and(value, quotes = TRUE), ". It must be one or more of ", vector_or(setdiff(names(SIR_SITE_PATTERNS), "screen"), quotes = TRUE, sort = FALSE), " (or a site as used in the {.help [clinical_breakpoints](AMR::clinical_breakpoints)} data set), combined with a comma.", call = FALSE)
    }
    # nasal decolonisation is topical use
    if ("decolonisation" %in% tokens) {
      tokens <- unique(c(tokens, "topical"))
    }
    paste(tokens[order(match(tokens, SIR_SITE_ORDER))], collapse = ",")
  }, character(1), USE.NAMES = FALSE)
  normalised[match(x, unique_x)]
}

# the sites of the user, with the sites that are related to them
sir_site_expand <- function(tokens) {
  unique(c(tokens, unlist(SIR_SITE_RELATED[vapply(SIR_SITE_RELATED, function(related) any(tokens %in% related), logical(1))])))
}

# whether a breakpoint with these sites does not contradict the sites set by the user
sir_site_fits <- function(breakpoint_tokens, user_tokens) {
  negated <- function(tokens) sub("^non-", "", tokens[startsWith(tokens, "non-")])
  if (any(negated(breakpoint_tokens) %in% user_tokens) || any(negated(user_tokens) %in% breakpoint_tokens)) {
    return(FALSE)
  }
  # a systemic infection can be any indication, but not one limited to the urinary tract
  if (("systemic" %in% breakpoint_tokens && "uti" %in% user_tokens) || ("uti" %in% breakpoint_tokens && "systemic" %in% user_tokens)) {
    return(FALSE)
  }
  indications <- c("meningitis", "endocarditis", "pneumonia", "mastitis", "respiratory", "metritis", "genital", "uti", "intestinal", "extraintestinal", "soft tissue", "skin", "wounds", "prophylaxis", "decolonisation")
  # "other" is any site that is not listed, so it contradicts every breakpoint that is limited to an indication
  if ("other" %in% user_tokens && !any(user_tokens %in% indications) && any(breakpoint_tokens %in% indications)) {
    return(FALSE)
  }
  groups <- list(route = c("iv", "oral", "topical", "inhaled"), indication = indications)
  user_tokens <- sir_site_expand(user_tokens)
  for (group in groups) {
    from_user <- intersect(user_tokens, group)
    from_breakpoint <- intersect(breakpoint_tokens, group)
    if (length(from_user) > 0 && length(from_breakpoint) > 0 && !any(from_user %in% from_breakpoint)) {
      return(FALSE)
    }
  }
  TRUE
}

# whether a breakpoint holds one of the sites that the user set, where "other" is also a breakpoint without a site
sir_site_given <- function(breakpoint_tokens, user_tokens) {
  any(breakpoint_tokens %in% sir_site_expand(user_tokens)) || ("other" %in% user_tokens && length(breakpoint_tokens) == 0)
}

# The position in SIR_SITE_ORDER, of the most systemic site if there are more. The other sites are the decimals, so that "Intravenous, Meningitis" comes before "Intravenous, Non-meningitis".
sir_site_rank <- function(x) {
  tokens <- sir_site_tokens(x)
  if (length(tokens) == 0) {
    return(as.double(match("other", SIR_SITE_ORDER)))
  }
  ranks <- sort(match(tokens, SIR_SITE_ORDER))
  sum(ranks / 100^(seq_along(ranks) - 1))
}

# Whether a blocking row has any effect, which is the definition used for clinical_breakpoints (#326): as.sir() must give another result without it. This takes one row number and the rows of one guideline, agent and method.
blocking_row_is_needed <- function(i, breakpoints) {
  row <- breakpoints[i, , drop = FALSE]
  others <- breakpoints[-i, , drop = FALSE]
  values <- c(others$breakpoint_S, others$breakpoint_R)
  values <- values[!is.na(values)]
  if (length(values) == 0) {
    return(FALSE)
  }
  if (row$method == "MIC") {
    input <- as.mic(sort(unique(pmax(0.001, c(0.001, 512, values / 2, values, values * 2)))))
  } else {
    input <- as.disk(sort(unique(pmin(50, c(6, 50, values - 1, values, values + 1)))))
  }
  sir <- function(reference_data, uti, site) {
    as.character(suppressMessages(suppressWarnings(as.sir(input,
      mo = as.character(row$mo), ab = as.character(row$ab), guideline = row$guideline, uti = uti, site = site,
      reference_data = reference_data, info = FALSE
    ))))
  }
  row_site <- if (is.na(row$site) || length(sir_site_tokens(row$site)) == 0) NA_character_ else c(NA_character_, paste(setdiff(sir_site_tokens(row$site), "screen"), collapse = ","))
  row_site <- unique(row_site[is.na(row_site) | nzchar(row_site)])
  for (uti in list(NA, FALSE, TRUE)) {
    for (site in row_site) {
      if (isTRUE(uti) && !is.na(site) && !grepl("uti", site, fixed = TRUE) && !isTRUE(row$uti)) {
        next
      }
      if (isFALSE(uti) && !is.na(site) && grepl("uti", site, fixed = TRUE)) {
        next
      }
      if (!identical(sir(breakpoints, uti, site), sir(others, uti, site))) {
        return(TRUE)
      }
    }
  }
  FALSE
}

as_sir_method <- function(method_short,
                          method_long,
                          x,
                          mo,
                          ab,
                          guideline,
                          uti,
                          capped_mic_handling,
                          as_wt_nwt,
                          add_intrinsic_resistance,
                          reference_data,
                          substitute_missing_r_breakpoint,
                          include_screening,
                          include_PKPD,
                          breakpoint_type,
                          host,
                          language,
                          verbose,
                          info,
                          conserve_capped_values = NULL,
                          site = NULL,
                          ...) {
  if (isTRUE(conserve_capped_values)) {
    deprecation_warning(old = "conserve_capped_values", new = "capped_mic_handling", fn = "as.sir", is_argument = TRUE)
    capped_mic_handling <- "conservative"
  }
  meet_criteria(x, allow_NA = TRUE, .call_depth = -2)
  meet_criteria(mo, allow_class = c("mo", "character"), has_length = c(1, length(x)), allow_NULL = TRUE, .call_depth = -2)
  meet_criteria(ab, allow_class = c("ab", "character"), has_length = c(1, length(x)), .call_depth = -2)
  meet_criteria(guideline, allow_class = "character", has_length = c(1, length(x)), .call_depth = -2)
  meet_criteria(uti, allow_class = c("logical", "character"), has_length = c(1, length(x)), allow_NULL = TRUE, allow_NA = TRUE, .call_depth = -2)
  meet_criteria(site, allow_class = c("logical", "character", "factor"), has_length = c(1, length(x)), allow_NULL = TRUE, allow_NA = TRUE, .call_depth = -2)
  meet_criteria(capped_mic_handling, allow_class = "character", has_length = 1, is_in = c("none", "conservative", "standard", "lenient"), .call_depth = -2)
  meet_criteria(as_wt_nwt, allow_class = "logical", has_length = 1, .call_depth = -2)
  meet_criteria(add_intrinsic_resistance, allow_class = "logical", has_length = 1, .call_depth = -2)
  meet_criteria(reference_data, allow_class = "data.frame", .call_depth = -2)
  meet_criteria(substitute_missing_r_breakpoint, allow_class = "logical", has_length = 1, .call_depth = -2)
  meet_criteria(include_screening, allow_class = "logical", has_length = 1, allow_NULL = TRUE, .call_depth = -2)
  meet_criteria(include_PKPD, allow_class = "logical", has_length = 1, .call_depth = -2)
  reference_data <- check_reference_data(reference_data, .call_depth = -2)
  meet_criteria(breakpoint_type, allow_class = "character", is_in = reference_data$type, has_length = 1, .call_depth = -2)
  meet_criteria(host, allow_class = c("character", "factor"), allow_NULL = TRUE, allow_NA = TRUE, .call_depth = -2)
  language <- validate_language(language)
  meet_criteria(verbose, allow_class = "logical", has_length = 1, .call_depth = -2)
  meet_criteria(info, allow_class = "logical", has_length = 1, .call_depth = -2)

  # backward compatibilty
  dots <- list(...)
  dots <- dots[which(!names(dots) %in% c("warn", "mo.bak", "is_data.frame", "as_wt_nwt"))]
  if (length(dots) != 0) {
    warning_("These arguments in {.help [{.fun as.sir}](AMR::as.sir)} are no longer used: ", vector_and(names(dots), quotes = "`"), ".", call = FALSE)
  }

  current_sir_interpretation_history <- NROW(AMR_env$sir_interpretation_history)
  custom_breakpoints_set <- !identical(reference_data, AMR::clinical_breakpoints)

  if (isTRUE(info) && message_not_thrown_before("as.sir", "sir_interpretation_history")) {
    message_("Run {.help [{.fun sir_interpretation_history}](AMR::sir_interpretation_history)} afterwards to retrieve a logbook with all details of the breakpoint interpretations.\n\n")
  }

  current_df <- tryCatch(get_current_data(NA, 0), error = function(e) NULL)

  # get guideline
  if (!is.null(current_df) && length(guideline) == 1 && guideline %in% colnames(current_df) && any(current_df[[guideline]] %like% "CLSI|EUCAST", na.rm = TRUE)) {
    guideline <- current_df[[guideline]]
  }
  guideline_coerced <- get_guideline(guideline, reference_data)

  # get host
  if (breakpoint_type == "animal") {
    if (is.null(host)) {
      host <- "dogs"
      if (isTRUE(info) && message_not_thrown_before("as.sir", "host_missing")) {
        message_("Animal hosts not set in {.arg host}, assuming {.code host = \"dogs\"}, since these have the highest breakpoint availability.\n\n")
      }
    }
  } else {
    if (!is.null(host) && !all(toupper(as.character(host)) %in% c("HUMAN", "ECOFF"))) {
      if (isTRUE(info) && message_not_thrown_before("as.sir", "assumed_breakpoint_animal")) {
        message_("Assuming {.code breakpoint_type = \"animal\"}, since {.arg host} is set.", ifelse(guideline_coerced %like% "EUCAST", " Do you also need to set {.code guideline = \"CLSI\"}?", ""), "\n\n")
      }
      breakpoint_type <- "animal"
    } else {
      host <- breakpoint_type
    }
  }

  if (!is.null(host) && !all(toupper(as.character(host)) %in% c("HUMAN", "ECOFF"))) {
    if (!is.null(current_df) && length(host) == 1 && host %in% colnames(current_df) && any(current_df[[host]] %like% "[A-Z]", na.rm = TRUE)) {
      host <- current_df[[host]]
    } else if (length(host) != length(x)) {
      # for dplyr's across()
      cur_column_dplyr <- import_fn("cur_column", "dplyr", error_on_fail = FALSE)
      if (!is.null(cur_column_dplyr) && is.data.frame(current_df)) {
        # try to get current column, which will only be available when in across()
        host <- tryCatch(cur_column_dplyr(),
          error = function(e) host
        )
      }
    }
  }
  host.bak <- host
  host <- convert_host(host, lang = language)
  if (any(is.na(host) & !is.na(host.bak)) && isTRUE(info) && message_not_thrown_before("as.sir", "missing_hosts")) {
    warning_("The following animal host(s) could not be coerced: ", vector_and(host.bak[is.na(host) & !is.na(host.bak)]), immediate = TRUE)
    message_(as_note = FALSE) # new line
  }
  # TODO #317: add a switch to turn this message off (in interactive sessions perhaps ask the user), default on
  # if (breakpoint_type == "animal" && isTRUE(info) && message_not_thrown_before("as.sir", "host_missing_breakpoints")) {
  #   if (guideline_coerced %like% "CLSI") {
  #     message_("Please note that in the absence of specific veterinary breakpoints for certain animal hosts, the CLSI guideline VET09 will be applied where possible.\n\n")
  #   }
  # }

  # get ab
  if (!is.null(current_df) && length(ab) == 1 && ab %in% colnames(current_df) && any(current_df[[ab]] %like% "[A-Z]", na.rm = TRUE)) {
    ab <- current_df[[ab]]
  } else if (length(ab) != length(x)) {
    # for dplyr's across()
    cur_column_dplyr <- import_fn("cur_column", "dplyr", error_on_fail = FALSE)
    if (!is.null(cur_column_dplyr) && is.data.frame(current_df)) {
      # try to get current column, which will only be available when in across()
      ab <- tryCatch(cur_column_dplyr(),
        error = function(e) ab
      )
    }
  }

  # get mo
  if (!is.null(current_df) && length(mo) == 1 && mo %in% colnames(current_df)) {
    mo_var_found <- paste0(" based on column {.field ", font_bold(mo), "}")
    mo <- current_df[[mo]]
  } else if (length(mo) != length(x)) {
    mo_var_found <- ""
    if (is.null(mo)) {
      tryCatch(
        {
          df <- get_current_data(arg_name = "mo", call = -3) # will return an error if not found
          mo <- NULL
          try(
            {
              mo <- suppressMessages(search_type_in_df(df, "mo", add_col_prefix = FALSE, info = info))
            },
            silent = TRUE
          )
          if (!is.null(df) && !is.null(mo) && is.data.frame(df)) {
            mo_var_found <- paste0(" based on column {.field ", font_bold(mo), "}")
            mo <- df[, mo, drop = TRUE]
          }
        },
        error = function(e) {
          mo <- NULL
        }
      )
    }
  } else {
    mo_var_found <- ""
  }
  if (is.null(mo)) {
    stop_("No information was supplied about the microorganisms (missing argument {.arg mo} and no column of class {.cls mo} found). See {.help [{.fun as.sir}](AMR::as.sir)}.\n\n",
      "To transform certain columns with e.g. mutate(), use ", highlight_code("data %>% mutate(across(..., as.sir, mo = x))"), ", where x is your column with microorganisms.\n",
      "To transform all ", method_long, " in a data set, use ", highlight_code("data %>% as.sir()"), " or ", highlight_code(paste0("data %>% mutate_if(is.", method_short, ", as.sir)")), ".",
      call = FALSE
    )
  }

  # get uti
  if (!is.null(current_df) && length(uti) == 1 && uti %in% colnames(current_df)) {
    uti <- current_df[[uti]]
  } else if (length(uti) != length(x)) {
    if (is.null(uti)) {
      tryCatch(
        {
          df <- get_current_data(arg_name = "uti", call = -3) # will return an error if not found
          uti <- NULL
          try(
            {
              uti <- suppressMessages(search_type_in_df(df, "uti", add_col_prefix = FALSE, info = info))
            },
            silent = TRUE
          )
          if (!is.null(df) && !is.null(uti) && is.data.frame(df)) {
            uti <- df[, uti, drop = TRUE]
          }
        },
        error = function(e) {
          uti <- NULL
        }
      )
    }
  }
  # TODO #318: derive uti from the specimen column here


  if (length(ab) == 1 && ab %like% paste0("as.", method_short)) {
    stop_("No unambiguous name was supplied about the antibiotic (argument {.arg ab}). See {.help [{.fun as.sir}](AMR::as.sir)}.", call = FALSE)
  }

  ab.bak <- trimws2(ab)
  ab <- suppressWarnings(as.ab(ab, info = FALSE))
  if (!is.null(list(...)$mo.bak)) {
    mo.bak <- list(...)$mo.bak
  } else {
    mo.bak <- mo
  }
  mo.bak <- trimws2(mo.bak)
  # be sure to take current taxonomy, as the 'clinical_breakpoints' data set only contains current taxonomy
  mo <- suppressWarnings(suppressMessages(as.mo(mo, keep_synonyms = FALSE, info = FALSE)))
  if (all(is.na(ab))) {
    if (isTRUE(info)) {
      message_("Returning NAs for unknown antibiotic: ", vector_and(ab.bak, sort = FALSE, quotes = TRUE),
        ". Rename this column to a valid name or code, and check the output with {.help [{.fun as.ab}](AMR::as.ab)}.",
        as_note = FALSE
      )
    }
    return(as.sir(rep(NA, length(x))))
  }
  if (length(mo) == 1) {
    mo <- rep(mo, length(x))
  }
  if (length(ab) == 1) {
    ab <- rep(ab, length(x))
    ab.bak <- rep(ab.bak, length(ab))
  }
  if (length(host) == 1) {
    host <- rep(host, length(x))
  }
  if (is.null(uti)) {
    uti <- NA
  }
  if (length(uti) == 1) {
    uti <- rep(uti, length(x))
  }
  # get site, from a column or as given, in the fixed codes of sir_site_tokens()
  if (!is.null(current_df) && length(site) == 1 && !is.na(site) && as.character(site) %in% colnames(current_df)) {
    site <- current_df[[as.character(site)]]
  }
  site <- sir_site_normalise(if (is.null(site)) NA_character_ else site)
  if (length(site) == 1) {
    site <- rep(site, length(x))
  }
  # a UTI as site is the same as `uti = TRUE`, which stays available for backward compatibility
  site_is_uti <- !is.na(site) & grepl("(^|,)uti(,|$)", site)
  if (any(site_is_uti & uti %in% FALSE)) {
    stop_("Arguments {.arg site} and {.arg uti} contradict each other: `site` indicates a urinary tract infection, while `uti = FALSE`.", call = FALSE)
  }
  uti[site_is_uti] <- TRUE
  if (isTRUE(add_intrinsic_resistance) && guideline_coerced %unlike% "EUCAST") {
    if (isTRUE(info) && message_not_thrown_before("as.sir", "intrinsic")) {
      message_("{.help [{.fun as.sir}](AMR::as.sir)}: using {.arg add_intrinsic_resistance} is only useful when using EUCAST guidelines, since the rules for intrinsic resistance are based on EUCAST.")
    }
  }

  # format agents ----
  agent_formatted <- paste0("{.field ", font_bold(ab.bak, collapse = NULL), "}")
  agent_name <- ab_name(ab, tolower = TRUE, language = NULL, info = info)
  same_ab <- generalise_antibiotic_name(ab) == generalise_antibiotic_name(agent_name)
  same_ab.bak <- generalise_antibiotic_name(ab.bak) == generalise_antibiotic_name(agent_name)
  agent_formatted[same_ab.bak] <- paste0(agent_formatted[same_ab.bak], " (", ab[same_ab.bak], ")")
  agent_formatted[!same_ab.bak & !same_ab] <- paste0(
    agent_formatted[!same_ab.bak & !same_ab],
    " (", ifelse(ab.bak[!same_ab.bak & !same_ab] == ab[!same_ab.bak & !same_ab],
      "",
      paste0(ab[!same_ab.bak & !same_ab], ", ")
    ),
    agent_name[!same_ab.bak & !same_ab],
    ")"
  )
  # this intro text will also be printed in the progress bar if the `progress` package is installed
  intro_txt <- paste0(
    "\u00a0\u00a0", AMR_env$bullet_icon, " Interpreting ", method_long, ": ", ifelse(isTRUE(list(...)$is_data.frame), "column ", ""),
    ifelse(length(unique(agent_formatted)) == 1, unique(agent_formatted), paste0(vector_and(agent_formatted, quotes = FALSE, sort = FALSE))),
    mo_var_found,
    ifelse(!custom_breakpoints_set,
      paste0(", ", vector_and(font_bold(guideline_coerced, collapse = NULL), quotes = FALSE)),
      ""
    ),
    "... "
  )

  # prepare used arguments ----
  method <- method_short

  metadata_mo <- get_mo_uncertainties()

  rise_warning <- FALSE
  rise_notes <- FALSE
  method_coerced <- toupper(method)
  ab_coerced <- as.ab(ab, info = FALSE)

  # which agents hold the breakpoints of the requested agents: the high-level aminoglycoside tests have two codes, and screening breakpoints are also for the regular agent if the user allows this
  ab_lookup <- function(ab_requested) {
    ab_requested <- as.character(ab_requested)
    ab_stored <- ab_requested
    ab_stored[ab_stored == "GEH"] <- "GEH-S"
    ab_stored[ab_stored == "STH"] <- "STH-S"
    from <- c(ab_requested, ab_requested)
    to <- c(ab_stored, if (isTRUE(include_screening)) ifelse(endsWith(ab_stored, "-S"), ab_stored, paste0(ab_stored, "-S")) else ab_stored)
    unique(data.frame(from = from, to = to, stringsAsFactors = FALSE))
  }
  ab_coerced_lookup <- ab_lookup(ab_coerced)
  if (!custom_breakpoints_set) {
    breakpoints <- reference_data %pm>%
      subset(guideline %in% guideline_coerced & method == method_coerced & ab %in% ab_coerced_lookup$to)
    if (any(ab_coerced == "AMX") && nrow(breakpoints[breakpoints$ab == "AMX", , drop = FALSE]) == 0) {
      ab_coerced[ab_coerced == "AMX"] <- "AMP"
      ab_coerced_lookup <- ab_lookup(ab_coerced)
      breakpoints <- reference_data %pm>%
        subset(guideline %in% guideline_coerced & method == method_coerced & ab %in% ab_coerced_lookup$to)
    }
  } else {
    breakpoints <- reference_data %pm>%
      subset(method == method_coerced & ab %in% ab_coerced_lookup$to)
  }


  # create the unique data frame to be filled to save time
  df <- data.frame(
    input_clean = x,
    input_original = x,
    guideline = guideline_coerced,
    mo = mo,
    ab = ab,
    result = NA_sir_,
    uti = uti,
    site = site,
    host = host,
    stringsAsFactors = FALSE
  )
  if (method == "mic") {
    if (any(guideline_coerced %like% "CLSI")) {
      # CLSI in log 2 ----
      # CLSI says: if MIC is not a log2 value it must be rounded up to the nearest log2 value
      log2_levels <- as.double(VALID_MIC_LEVELS[which(VALID_MIC_LEVELS %in% 2^c(-20:20))])
      test_values <- df$input_clean
      test_values_dbl <- as.double(test_values)
      test_values_dbl[test_values %like% "^>[0-9]"] <- test_values_dbl[test_values %like% "^>[0-9]"] + 0.0000001
      test_values_dbl[test_values %like% "^<[0-9]"] <- test_values_dbl[test_values %like% "^<[0-9]"] - 0.0000001
      test_outcome <- vapply(
        FUN.VALUE = double(1),
        test_values_dbl,
        function(mic_val) {
          if (is.na(mic_val)) {
            return(NA_real_)
          } else {
            log2_val <- COMMON_MIC_VALUES[which(COMMON_MIC_VALUES >= as.double(mic_val))][1]
            if (!is.na(log2_val) && as.double(mic_val) != log2_val) {
              if (message_not_thrown_before("as.sir", "CLSI", "MICupscaling")) {
                warning_("Some MICs were converted to the nearest higher log2 level, following the CLSI interpretation guideline.")
              }
              return(as.double(log2_val)) # will be MIC later
            } else {
              return(as.double(mic_val))
            }
          }
        }
      )
      df$input_clean[which(df$guideline %like% "CLSI" & test_values != test_outcome)] <- test_outcome[which(df$guideline %like% "CLSI" & test_values != test_outcome)]
    }
    df$input_clean <- as.mic(df$input_clean)
  } else if (method == "disk") {
    # when as.sir.disk is called directly
    df$input_clean <- as.disk(df$input_clean)
  }

  df_unique <- unique(df[, c("guideline", "mo", "ab", "uti", "site", "host"), drop = FALSE])
  mo_grams <- suppressWarnings(suppressMessages(mo_gramstain(df_unique$mo, language = NULL, keep_synonyms = FALSE)))

  # get all breakpoints, use humans as backup for animals
  breakpoint_type_lookup <- breakpoint_type
  if (breakpoint_type == "animal") {
    breakpoint_type_lookup <- c(breakpoint_type, "human")
  }
  breakpoints <- breakpoints %pm>%
    subset(type %in% breakpoint_type_lookup)

  is_screening_row <- function(df) {
    df$site %like% "screen" | df$ref_tbl %like% "screen" | as.character(df$ab) %like% "-S$"
  }
  screening_left_out <- FALSE
  if (isFALSE(include_screening)) {
    # remove screening rules from the breakpoints table, on explicit request also for a screening agent
    screening_left_out <- any(is_screening_row(breakpoints) & as.character(breakpoints$ab) %like% "-S$")
    breakpoints <- breakpoints[!is_screening_row(breakpoints), , drop = FALSE]
  } else if (is.null(include_screening)) {
    # at default, screening breakpoints are only for an agent that indicates screening itself
    breakpoints <- breakpoints[!is_screening_row(breakpoints) | as.character(breakpoints$ab) %like% "-S$", , drop = FALSE]
  }
  # the breakpoints are from here on known by the requested agent, while sir_interpretation_history() shows the agent that holds them, e.g., FOX-S for FOX
  breakpoints$ab_stored <- as.character(breakpoints$ab)
  if (nrow(breakpoints) > 0) {
    for (j in rev(seq_len(nrow(ab_coerced_lookup)))) {
      breakpoints$ab[as.character(breakpoints$ab) == ab_coerced_lookup$to[j]] <- ab_coerced_lookup$from[j]
    }
  }
  if (isFALSE(include_PKPD)) {
    # remove PKPD rules from the breakpoints table
    breakpoints <- breakpoints %pm>%
      subset(mo != "UNKNOWN" & ref_tbl %unlike% "PK.*PD")
  }

  notes <- character(0)
  # guidelines of the results that are NA because their breakpoints are missing from the source, one element per result (#335)
  missing_in_source <- character(0)
  missing_in_source_ab <- character(0)

  if (any(guideline_coerced %like% "EUCAST")) {
    any_is_intrinsic_resistant <- FALSE
    add_intrinsic_resistance_to_AMR_env()
  }

  if (isTRUE(info) && (nrow(df_unique) < 10 || nrow(breakpoints) == 0)) {
    # only print intro under 10 items, otherwise progressbar will print this and then it will be printed double
    message_(intro_txt, appendLF = FALSE, as_note = FALSE)
  }
  p <- progress_ticker(n = nrow(df_unique), n_min = 10, print = isTRUE(info), title = intro_txt, only_bar_percent = TRUE)
  has_progress_bar <- !is.null(import_fn("progress_bar", "progress", error_on_fail = FALSE)) && nrow(df_unique) >= 10
  on.exit(close(p))

  if (isTRUE(screening_left_out) && nrow(breakpoints) == 0) {
    # a note, as this may be by accident
    message_("Returning NAs for ", vector_and(unique(as.character(ab_coerced)), quotes = TRUE), ": this is a screening agent, while `include_screening = FALSE` leaves out screening breakpoints.")
    out <- data.frame(
      datetime = rep(Sys.time(), nrow(df)),
      index = seq_len(nrow(df)),
      method = rep(method_coerced, nrow(df)),
      ab_given = ab.bak,
      mo_given = as.character(mo.bak),
      host_given = as.character(host),
      input_given = as.character(df$input_original),
      ab = as.character(df$ab),
      mo = as.character(df$mo),
      host = as.character(df$host),
      input = as.character(df$input_clean),
      outcome = rep(NA_sir_, nrow(df)),
      notes = rep("Screening breakpoints were left out, since `include_screening = FALSE`.", nrow(df)),
      guideline = df$guideline,
      ref_table = rep(NA_character_, nrow(df)),
      uti = df$uti,
      breakpoint_S_R = rep(NA_character_, nrow(df)),
      site = rep(NA_character_, nrow(df)),
      stringsAsFactors = FALSE
    )
    AMR_env$sir_interpretation_history <- rbind_AMR(AMR_env$sir_interpretation_history, out[!is.na(out$input_given), , drop = FALSE])
    load_mo_uncertainties(metadata_mo)
    return(rep(NA_sir_, nrow(df)))
  }

  if (nrow(breakpoints) == 0) {
    # apparently no breakpoints found
    if (isTRUE(info)) {
      message_(font_grey_bg(font_black(" NO BREAKPOINTS ")), as_note = FALSE)
    }

    load_mo_uncertainties(metadata_mo)
    return(rep(NA_sir_, nrow(df)))
  }

  vectorise_log_entry <- function(x, len) {
    if (length(x) == 1 && len > 1) {
      rep(x, len)
    } else {
      x
    }
  }

  # run the rules (df_unique is a row combination per mo/ab/uti/host) ----
  for (i in seq_len(nrow(df_unique))) {
    p$tick()
    guideline_current <- df_unique[i, "guideline", drop = TRUE]
    mo_current <- df_unique[i, "mo", drop = TRUE]
    mo_gram_current <- mo_grams[i]
    ab_current <- df_unique[i, "ab", drop = TRUE]
    host_current <- df_unique[i, "host", drop = TRUE]
    uti_current <- df_unique[i, "uti", drop = TRUE]
    site_current <- df_unique[i, "site", drop = TRUE]
    notes_current <- character(0)
    rows <- which(as.character(df$mo) == mo_current & df$ab == ab_current & df$host == host_current & df$guideline == guideline_current)
    # also filter on UTIs and sites, of which NA is a value on its own
    rows <- rows[df$uti[rows] %in% uti_current & df$site[rows] %in% site_current]

    if (length(rows) == 0) {
      # this can happen if a host is unavailable, just continue with the next one, since a note about hosts having NA are already given at this point
      next
    }
    input_clean <- df[rows, "input_clean", drop = TRUE]
    input_original <- df[rows, "input_original", drop = TRUE]
    notes_current <- rep("", length(rows))
    new_sir <- rep(NA_sir_, length(rows))

    # find different mo properties, as fast as possible
    # TODO #317: for VET09, keep E. coli, also when users have Proteus in their data set
    # TODO #317: look up which species, at least E. coli, perhaps also Staph or Strep
    mo_current_genus <- AMR_env$MO_lookup$mo[match(AMR_env$MO_lookup$genus[match(mo_current, AMR_env$MO_lookup$mo)], AMR_env$MO_lookup$fullname)]
    mo_current_family <- AMR_env$MO_lookup$mo[match(AMR_env$MO_lookup$family[match(mo_current, AMR_env$MO_lookup$mo)], AMR_env$MO_lookup$fullname)]
    mo_current_order <- AMR_env$MO_lookup$mo[match(AMR_env$MO_lookup$order[match(mo_current, AMR_env$MO_lookup$mo)], AMR_env$MO_lookup$fullname)]
    mo_current_class <- AMR_env$MO_lookup$mo[match(AMR_env$MO_lookup$class[match(mo_current, AMR_env$MO_lookup$mo)], AMR_env$MO_lookup$fullname)]
    mo_current_rank <- AMR_env$MO_lookup$rank[match(mo_current, AMR_env$MO_lookup$mo)]
    mo_current_name <- AMR_env$MO_lookup$fullname[match(mo_current, AMR_env$MO_lookup$mo)]
    mo_current_oxygen_tolerance <- AMR_env$MO_lookup$oxygen_tolerance[match(mo_current, AMR_env$MO_lookup$mo)]
    if (mo_current %in% AMR::microorganisms.groups$mo) {
      # get the species group (might be more than 1 entry)
      mo_current_species_group <- AMR::microorganisms.groups$mo_group[which(AMR::microorganisms.groups$mo == mo_current)]
    } else {
      mo_current_species_group <- NULL
    }
    mo_current_gram <- structure(character(0), class = c("mo", "character"))
    if (identical(mo_gram_current, "Gram-negative")) {
      mo_current_gram <- c(mo_current_gram, "B_GRAMN")
      if (identical(mo_current_oxygen_tolerance, "anaerobe")) {
        mo_current_gram <- c(mo_current_gram, "B_ANAER", "B_ANAER-NEG")
      }
    } else if (identical(mo_gram_current, "Gram-positive")) {
      mo_current_gram <- c(mo_current_gram, "B_GRAMP")
      if (identical(mo_current_oxygen_tolerance, "anaerobe")) {
        mo_current_gram <- c(mo_current_gram, "B_ANAER", "B_ANAER-POS")
      }
    }
    mo_current_other <- structure("UNKNOWN", class = c("mo", "character"))
    # formatted for notes
    mo_formatted <- mo_current_name
    if (!mo_current_rank %in% c("domain", "kingdom", "phylum", "class", "order")) {
      mo_formatted <- font_italic(mo_formatted, collapse = NULL)
    }
    ab_formatted <- paste0(
      suppressMessages(suppressWarnings(ab_name(ab_current, language = NULL, tolower = TRUE, info = info))),
      " (", ab_current, ")"
    )

    # gather all available breakpoints for current MO
    # TODO #317: for VET09, do not filter out E. coli and such
    # For custom reference_data: skip guideline filter when guideline_current is not in the data (#239)
    guideline_filter_current <- if (custom_breakpoints_set &&
      !guideline_current %in% breakpoints$guideline) {
      unique(breakpoints$guideline)
    } else {
      guideline_current
    }
    breakpoints_current <- breakpoints %pm>%
      subset(ab == ab_current & guideline %in% guideline_filter_current) %pm>%
      subset(mo %in% c(
        mo_current, mo_current_genus, mo_current_family,
        mo_current_order, mo_current_class,
        mo_current_species_group,
        mo_current_gram,
        mo_current_other
      ))

    if (breakpoint_type == "animal") {
      host_matched <- breakpoints_current[which(breakpoints_current$host == host_current), , drop = FALSE]
      if (nrow(host_matched) > 0) {
        breakpoints_current <- host_matched
      } else {
        # fall back to host-agnostic rows (host = NA) for custom breakpoint tables (#239)
        breakpoints_current <- breakpoints_current[which(is.na(breakpoints_current$host)), , drop = FALSE]
      }
    }

    ## fall-back methods for veterinary guidelines ----
    ## TODO #317: properly implement this
    if (FALSE) {
      # if (breakpoint_type == "animal" && !host_current %in% breakpoints_current$host) {
      if (guideline_coerced %like% "CLSI") {
        # VET09 says that staph/strep/enterococcus BP can be extrapolated to all Gr+ cocci except for intrinsic resistance, so take all Gr+ cocci:
        gram_plus_cocci_vet09 <- microorganisms$mo[microorganisms$genus %in% c("Staphylococcus", "Streptococcus", "Peptostreptococcus", "Aerococcus", "Micrococcus") & microorganisms$rank == "genus"] # TODO #317: should probably include genera formerly part of these

        # HUMAN SUBSTITUTES
        if (ab_current == "AZM" && mo_current_genus %in% gram_plus_cocci_vet09 && host_current %in% c("dogs", "cats", "horse")) {
          # azithro can take human breakpoints for these agents
          breakpoints_current <- breakpoints_current %pm>% subset(host == "human")
          notes_current <- c(notes_current, paste0("Using ", font_bold("human"), " breakpoints for ", ab_formatted, " in Gram-positive cocci based on CLSI VET09."))
        } else if (ab_current == "CTX" && mo_current_order == "B_[ORD]_ENTRBCTR" && host_current %in% c("dogs", "cats", "horse")) {
          # cefotax can take human breakpoints for these agents
          breakpoints_current <- breakpoints_current %pm>% subset(host == "human")
          notes_current <- c(notes_current, paste0("Using ", font_bold("human"), " breakpoints for ", ab_formatted, " in Enterobacterales based on CLSI VET09."))
        } else if (ab_current == "CAZ" && (mo_current_order == "B_[ORD]_ENTRBCTR" | mo_current == "B_PSDMN_AERG") && host_current %in% c("dogs", "cats", "horse")) {
          # cefta can take human breakpoints for these agents
          breakpoints_current <- breakpoints_current %pm>% subset(host == "human")
          notes_current <- c(notes_current, paste0("Using ", font_bold("human"), " breakpoints for ", ab_formatted, " in Enterobacterales and ", font_italic("P. aeruginosa"), " based on CLSI VET09."))
        } else if (ab_current == "ERY" && mo_current_genus %in% gram_plus_cocci_vet09 && host_current %in% c("dogs", "cats", "horse")) {
          # erythro can take human breakpoints for these agents
          breakpoints_current <- breakpoints_current %pm>% subset(host == "human")
          notes_current <- c(notes_current, paste0("Using ", font_bold("human"), " breakpoints for ", ab_formatted, " in Gram-positive cocci based on CLSI VET09."))
        } else if (ab_current == "IPM" && (mo_current_order == "B_[ORD]_ENTRBCTR" | mo_current == "B_PSDMN_AERG") && host_current %in% c("dogs", "cats", "horse")) {
          # imipenem can take human breakpoints for these agents
          breakpoints_current <- breakpoints_current %pm>% subset(host == "human")
          notes_current <- c(notes_current, paste0("Using ", font_bold("human"), " breakpoints for ", ab_formatted, " in Enterobacterales and ", font_italic("P. aeruginosa"), " based on CLSI VET09."))
        } else if (ab_current == "LNZ" && mo_current_genus %in% gram_plus_cocci_vet09 && host_current %in% c("dogs", "cats")) {
          # linezolid can take human breakpoints for these agents
          breakpoints_current <- breakpoints_current %pm>% subset(host == "human")
          notes_current <- c(notes_current, paste0("Using ", font_bold("human"), " breakpoints for ", ab_formatted, " in staphylococci/enterococci based on CLSI VET09."))
        } else if (ab_current == "NIT" && host_current %in% c("dogs", "cats")) {
          # nitro can take human breakpoints for these agents
          breakpoints_current <- breakpoints_current %pm>% subset(host == "human")
          notes_current <- c(notes_current, paste0("Using ", font_bold("human"), " breakpoints for ", ab_formatted, " based on CLSI VET09."))
        } else if (ab_current == "PEN" && mo_current_genus %in% gram_plus_cocci_vet09 && host_current %in% c("dogs", "cats")) {
          # penicillin can take human breakpoints for these agents
          breakpoints_current <- breakpoints_current %pm>% subset(host == "human")
          notes_current <- c(notes_current, paste0("Using ", font_bold("human"), " breakpoints for ", ab_formatted, " in Gram-positive cocci based on CLSI VET09."))
        } else if (ab_current == "RIF" && mo_current_genus %in% gram_plus_cocci_vet09 && host_current %in% c("dogs", "cats")) {
          # rifampicin can take human breakpoints for staphylococci
          breakpoints_current <- breakpoints_current %pm>% subset(host == "human")
          notes_current <- c(notes_current, paste0("Using ", font_bold("human"), " breakpoints for ", ab_formatted, " in staphylococci based on CLSI VET09."))
        } else if (ab_current == "SXT" && host_current %in% c("dogs", "cats", "horse")) {
          # trimethoprim-sulfamethoxazole (TMS) can take human breakpoints for these agents
          breakpoints_current <- breakpoints_current %pm>% subset(host == "human")
          notes_current <- c(notes_current, paste0("Using ", font_bold("human"), " breakpoints for ", ab_formatted, " based on CLSI VET09."))
        } else if (ab_current == "VAN" && host_current %in% c("dogs", "cats", "horse")) {
          # vancomycin can take human breakpoints in these hosts
          breakpoints_current <- breakpoints_current %pm>% subset(host == "human")
          notes_current <- c(notes_current, paste0("Using ", font_bold("human"), " breakpoints for ", ab_formatted, " based on CLSI VET09."))
        } else if (host_current %in% c("dogs", "cats") && (mo_current_genus %in% c("B_AMYCS", "B_NOCRD", "B_CMPYL", "B_CRYNB", "B_ENTRC", "B_MYCBC", "B_PSDMN", "B_AERMN") | mo_current_class == "B_[CLS]_BTPRTBCT" | mo_current == "B_LISTR_MNCY")) {
          # dog breakpoints if no canine/feline
          # TODO #317: check whether dog breakpoints are still available at this point
          breakpoints_current <- breakpoints_current %pm>% subset(host == "human") # WRONG
          notes_current <- c(notes_current, paste0("Using ", font_bold("human"), " breakpoints for ", mo_formatted, " based on CLSI VET09."))
        } else {
          # no specific CLSI solution for this, so only filter on current host (if no breakpoints available -> too bad)
          breakpoints_current <- breakpoints_current %pm>%
            subset(host == host_current)
        }
      }
    }

    if (NROW(breakpoints_current) == 0) {
      out <- data.frame(
        # recycling 1 to 2 rows does not always seem to work, which is why vectorise_log_entry() was added
        datetime = vectorise_log_entry(Sys.time(), length(rows)),
        index = rows,
        method = vectorise_log_entry(method_coerced, length(rows)),
        ab_given = vectorise_log_entry(ab.bak[match(ab_current, df$ab)][1], length(rows)),
        mo_given = vectorise_log_entry(mo.bak[match(mo_current, df$mo)][1], length(rows)),
        host_given = vectorise_log_entry(host.bak[match(host_current, df$host)][1], length(rows)),
        input_given = vectorise_log_entry(as.character(input_original), length(rows)),
        ab = vectorise_log_entry(ab_current, length(rows)),
        mo = vectorise_log_entry(mo_current, length(rows)),
        host = vectorise_log_entry(host_current, length(rows)),
        input = vectorise_log_entry(as.character(input_clean), length(rows)),
        outcome = vectorise_log_entry(NA_sir_, length(rows)),
        notes = vectorise_log_entry("No breakpoint available", length(rows)),
        guideline = vectorise_log_entry(guideline_current, length(rows)),
        ref_table = vectorise_log_entry(NA_character_, length(rows)),
        uti = vectorise_log_entry(uti_current, length(rows)),
        breakpoint_S_R = vectorise_log_entry(NA_character_, length(rows)),
        site = vectorise_log_entry(NA_character_, length(rows)),
        stringsAsFactors = FALSE
      )
      out <- subset(out, !is.na(input_given))
      AMR_env$sir_interpretation_history <- rbind_AMR(AMR_env$sir_interpretation_history, out)
      notes <- c(notes, notes_current)
      next
    }

    # if the user set a site, keep only the breakpoints that do not contradict it (a breakpoint without a site always fits); PK/PD breakpoints are no fallback for a breakpoint that exists for other sites only
    if (!is.na(site_current)) {
      site_tokens_current <- strsplit(site_current, ",", fixed = TRUE)[[1]]
      site_fits <- vapply(breakpoints_current$site, function(s) sir_site_fits(sir_site_tokens(s), site_tokens_current), logical(1), USE.NAMES = FALSE)
      if (any(!site_fits)) {
        breakpoints_current <- breakpoints_current[site_fits & as.character(breakpoints_current$mo) != "UNKNOWN", , drop = FALSE]
      }
    }

    # a breakpoint for topical use only applies to topical use, and topical use only takes such breakpoints: for topical use, EUCAST gives cut-off values instead of clinical breakpoints (#347)
    is_topical_breakpoint <- vapply(breakpoints_current$site, function(s) "topical" %in% sir_site_tokens(s), logical(1), USE.NAMES = FALSE)
    if (!is.na(site_current) && "topical" %in% strsplit(site_current, ",", fixed = TRUE)[[1]]) {
      breakpoints_current <- breakpoints_current[is_topical_breakpoint, , drop = FALSE]
    } else {
      breakpoints_current <- breakpoints_current[!is_topical_breakpoint, , drop = FALSE]
    }

    # if the user explicitly set uti, keep only those rows
    uti_assumed <- FALSE
    if (!is.na(uti_current)) {
      breakpoints_current <- breakpoints_current[breakpoints_current$uti == uti_current, , drop = FALSE]
    } else if (any(breakpoints_current$uti %in% TRUE)) {
      # uti is unknown: non-UTI rows take precedence over UTI rows, and UTI rows are only used if there are no non-UTI rows. A non-UTI breakpoint applies at any taxonomic level, but a non-UTI row without breakpoints (a 'blocking row') is no breakpoint, so it only applies if it is more specific than the UTI rows: at the same level or above, it does not override a UTI breakpoint.
      # taxonomic level without the 0.1 that a blocking row adds to its rank_index, e.g. 3.1 -> 3 and 2.6 -> 2.5
      taxonomic_level <- round(breakpoints_current$rank_index * 2) / 2
      is_blocking <- is.na(breakpoints_current$breakpoint_S) & is.na(breakpoints_current$breakpoint_R)
      is_uti <- breakpoints_current$uti %in% TRUE
      # a UTI row without breakpoints is no breakpoint either, so it does not take precedence over anything
      is_uti_breakpoint <- is_uti & !is_blocking
      too_broad <- !is_uti & is_blocking & any(is_uti_breakpoint) & taxonomic_level >= suppressWarnings(min(taxonomic_level[is_uti_breakpoint]))
      breakpoints_current <- breakpoints_current[!too_broad, , drop = FALSE]
      if (any(!breakpoints_current$uti %in% TRUE)) {
        if (length(unique(breakpoints_current$site)) > 1) {
          notes_current <- paste0(
            notes_current, "\n",
            paste0("Breakpoints for UTI ", font_bold("and"), " non-UTI available for ", ab_formatted, " in ", mo_formatted, " - assuming non-UTI. Use argument `uti` to set which isolates are from urine. See `?as.sir`.")
          )
        }
        breakpoints_current <- breakpoints_current[!breakpoints_current$uti %in% TRUE, , drop = FALSE]
      } else {
        uti_assumed <- TRUE
      }
    }

    # build a helper factor so FALSE < NA < TRUE
    uti_index <- factor(
      ifelse(is.na(breakpoints_current$uti), "NA",
        as.character(breakpoints_current$uti)
      ),
      levels = c("FALSE", "NA", "TRUE")
    )

    # sort on taxonomic rank first (this will e.g. prefer 'species' breakpoints over 'order' breakpoints), within a rank on the site that the user set, then on whether it is a blocking row, on most to least systemic site, and finally on UTI
    site_tokens_current <- if (is.na(site_current)) character(0) else strsplit(site_current, ",", fixed = TRUE)[[1]]
    # the more of the sites set by the user a breakpoint holds, the earlier it comes, e.g. "Topical, Nasal decolonisation" before "Topical" for `site = "topical, decolonisation"`
    site_not_given <- vapply(breakpoints_current$site, function(s) {
      tokens <- sir_site_tokens(s)
      if (!sir_site_given(tokens, site_tokens_current)) {
        return(0)
      }
      -max(1, sum(tokens %in% sir_site_expand(site_tokens_current)))
    }, double(1), USE.NAMES = FALSE)
    if (length(site_tokens_current) == 0) {
      site_not_given[] <- 0
    }
    site_rank <- vapply(breakpoints_current$site, sir_site_rank, double(1), USE.NAMES = FALSE)
    breakpoints_current <- breakpoints_current[order(round(breakpoints_current$rank_index * 2) / 2, site_not_given, breakpoints_current$rank_index, site_rank, uti_index), , drop = FALSE]

    # throw messages for different body sites
    site <- breakpoints_current[1L, "site", drop = FALSE] # this is the one we'll take
    if (is.na(site)) {
      site <- paste0("an unspecified body site")
    } else {
      site <- paste0("body site '", site, "'")
    }
    if (isTRUE(uti_assumed)) {
      # only UTI breakpoints available, noted for every interpretation so that sir_interpretation_history() shows it
      notes_current <- paste0(
        notes_current, "\n",
        paste0("Breakpoints for ", font_bold(ab_formatted), " in ", mo_formatted, " are only available for (uncomplicated) urinary tract infections (UTI) - assuming `uti = TRUE`. Use `uti = FALSE` to prevent this.")
      )
    } else if (nrow(breakpoints_current) > 1 && length(unique(breakpoints_current$site)) > 1 && all(breakpoints_current$uti == FALSE, na.rm = TRUE)) {
      # breakpoints for multiple body sites available, noted for every interpretation so that sir_interpretation_history() shows it
      notes_current <- paste0(
        notes_current, "\n",
        paste0("Multiple breakpoints available for ", font_bold(ab_formatted), " in ", mo_formatted, " - assuming ", site, ".")
      )
    }

    # first check if mo is intrinsic resistant
    if (isTRUE(add_intrinsic_resistance) && guideline_current %like% "EUCAST" && paste(mo_current, ab_current) %in% AMR_env$intrinsic_resistant) {
      new_sir <- rep(as.sir("R"), length(rows))
      notes_current <- paste0(
        notes_current, "\n",
        paste0("Intrinsic resistance applied for ", ab_formatted, " in ", mo_formatted, ".")
      )
    } else if (nrow(breakpoints_current) == 0) {
      # no rules available
      new_sir <- rep(NA_sir_, length(rows))
    } else {
      # then run the rules
      breakpoints_current <- breakpoints_current[1L, , drop = FALSE]
      if (is.na(breakpoints_current$breakpoint_S) && is.na(breakpoints_current$breakpoint_R) && isTRUE(grepl("missing from the source", breakpoints_current$note, fixed = TRUE))) {
        # a blocking row for breakpoints that the guideline has, but that are missing from the source: e.g., CLSI 2011-2019 for Enterobacterales (#335)
        missing_in_source <- c(missing_in_source, rep(guideline_current, sum(!is.na(input_original))))
        missing_in_source_ab <- c(missing_in_source_ab, as.character(ab_current))
        notes_current <- paste0(
          notes_current, "\n",
          paste0("Breakpoints for ", ab_formatted, " in ", mo_formatted, " are missing from the source of ", guideline_current, " - returning NA.")
        )
      }
      if (breakpoints_current$rank_index > 3) {
        # we resort to a high-level taxonomic record since there are no breakpoint on genus (rank_index = 3) or lower, so note this
        notes_current <- paste0(
          "No genus- or species-level breakpoint available - applying higher taxonomic level instead.\n",
          notes_current
        )
      }

      if (isTRUE(substitute_missing_r_breakpoint) && !is.na(breakpoints_current$breakpoint_S) && is.na(breakpoints_current$breakpoint_R)) {
        # breakpoints_current only has 1 row at this moment
        breakpoints_current$breakpoint_R <- breakpoints_current$breakpoint_S
        notes_current <- paste0(
          notes_current, "\n",
          ifelse(!is.na(breakpoints_current$breakpoint_S) & is.na(breakpoints_current$breakpoint_R),
            "NAs because of missing R breakpoints were substituted with R since substitute_missing_r_breakpoint = TRUE.",
            ""
          )
        )
      }

      breakpoint_S_R_published <- paste0(breakpoints_current[, "breakpoint_S", drop = TRUE], "-", breakpoints_current[, "breakpoint_R", drop = TRUE])
      # EUCAST indicates that there is no S category with an off-scale S breakpoint of 0.001 mg/L, so that wild-type isolates are I, also below that value; capped MICs such as "<=0.5" must then not be S or NI (#295). clinical_breakpoints holds this as the lowest MIC level, and reference_data may hold it as 0.001.
      no_S_category <- method == "mic" & isTRUE(breakpoints_current$breakpoint_S <= 0.001)
      middle_sir <- if (isTRUE(breakpoints_current$is_SDD)) as.sir("SDD") else as.sir("I")
      clsi_closed_R <- !custom_breakpoints_set & guideline_current %like% "CLSI"
      capped_low_not_R <- (as.character(input_original) %like% "^<[0-9]" & as.double(input_clean) <= breakpoints_current$breakpoint_R) |
        (as.character(input_original) %like% "^<=[0-9]" & (as.double(input_clean) < breakpoints_current$breakpoint_R |
          (!clsi_closed_R & as.double(input_clean) == breakpoints_current$breakpoint_R)))
      capped_low_middle <- capped_mic_handling != "none" & no_S_category & capped_low_not_R %in% TRUE
      # capped values only get a forced S or R if the guideline has such a category for this drug-bug combination
      has_S_category <- !is.na(breakpoints_current$breakpoint_S) & !no_S_category
      has_R_category <- !is.na(breakpoints_current$breakpoint_R)

      notes_current <- paste0(
        notes_current, "\n",
        ifelse(breakpoints_current$mo == "UNKNOWN" | breakpoints_current$ref_tbl %like% "PK.*PD",
          "Some PK/PD breakpoints were applied - use `include_PKPD = FALSE` to prevent this.",
          ""
        ),
        "\n",
        ifelse(breakpoints_current$site %like% "screen" | breakpoints_current$ref_tbl %like% "screen",
          "Some screening breakpoints were applied - use `include_screening = FALSE` to prevent this.",
          ""
        ),
        "\n",
        ifelse(breakpoints_current$site %like% "topical" & !breakpoints_current$site %like% "decoloni[sz]ation",
          "A value for topical use was applied, which for EUCAST is a cut-off value and not a clinical breakpoint.",
          ""
        ),
        "\n",
        ifelse(method == "mic" & capped_mic_handling == "none" & as.character(input_original) %like% "^[<>][0-9]" &
          ((as.character(input_original) %like% "^<" & as.double(input_clean) > breakpoints_current$breakpoint_S) |
            (as.character(input_original) %like% "^>" & as.double(input_clean) < breakpoints_current$breakpoint_R)),
        paste0("Operators such as '<' and '>' were ignored since capped_mic_handling = \"", capped_mic_handling, "\"."),
        ""
        ),
        "\n",
        ifelse(capped_low_middle | (method == "mic" & capped_mic_handling %in% c("standard", "lenient") & no_S_category & has_R_category &
          as.character(input_original) %like% ifelse(capped_mic_handling == "lenient", "^[<]=?[0-9]", "^[<][0-9]")),
        paste0("MIC values with the operator '<' or '<=' are considered '", middle_sir, "', not 'S' or 'NI', since the guideline has no S category for this drug-bug combination (off-scale S breakpoint)."),
        ""
        ),
        "\n",
        ifelse(method == "mic" & capped_mic_handling == "standard" & has_S_category & as.character(input_original) %like% "^[<][0-9]",
          paste0("MIC values with the operator '<' are considered 'S' since capped_mic_handling = \"", capped_mic_handling, "\"."),
          ""
        ),
        "\n",
        ifelse(method == "mic" & capped_mic_handling == "standard" & has_R_category & as.character(input_original) %like% "^[>][0-9]",
          paste0("MIC values with the operator '>' are considered 'R' since capped_mic_handling = \"", capped_mic_handling, "\"."),
          ""
        ),
        "\n",
        ifelse(method == "mic" & capped_mic_handling == "lenient" & has_S_category & as.character(input_original) %like% "^[<]=?[0-9]",
          paste0("MIC values with the operator '<' or '<=' are considered 'S' since capped_mic_handling = \"", capped_mic_handling, "\"."),
          ""
        ),
        "\n",
        ifelse(method == "mic" & capped_mic_handling == "lenient" & has_R_category & as.character(input_original) %like% "^[>]=?[0-9]",
          paste0("MIC values with the operator '>' or '>=' are considered 'R' since capped_mic_handling = \"", capped_mic_handling, "\"."),
          ""
        ),
        "\n",
        ifelse(method == "mic" & capped_mic_handling == "conservative" & !capped_low_middle & as.character(input_original) %like% "^[<>][0-9]" &
          ((as.character(input_original) %like% "^<" & as.double(input_clean) > breakpoints_current$breakpoint_S) |
            (as.character(input_original) %like% "^>" & as.double(input_clean) < breakpoints_current$breakpoint_R)),
        paste0("MIC values are considered 'NI' (non-interpretable) if the true MIC could be at either side of the breakpoint and capped_mic_handling = \"", capped_mic_handling, "\"."),
        ""
        ),
        "\n",
        ifelse(method == "mic" & capped_mic_handling %in% c("conservative", "standard") & !capped_low_middle & as.character(input_original) %like% "^<=[0-9]" & as.double(input_clean) > breakpoints_current$breakpoint_S,
          paste0("MIC values are considered 'NI' (non-interpretable) if the true MIC could be at either side of the breakpoint and capped_mic_handling = \"", capped_mic_handling, "\"."),
          ""
        ),
        "\n",
        ifelse(method == "mic" & capped_mic_handling %in% c("conservative", "standard") & as.character(input_original) %like% "^>=[0-9]" & as.double(input_clean) <= breakpoints_current$breakpoint_R,
          paste0("MIC values are considered 'NI' (non-interpretable) if the true MIC could be at either side of the breakpoint and capped_mic_handling = \"", capped_mic_handling, "\"."),
          ""
        )
      )

      ## actual interpretation ----
      if (method == "mic") {
        new_sir <- case_when_AMR(
          is.na(input_clean) ~ NA_sir_,

          # no S category: capped values that cannot be R are I (or SDD), regardless of capped_mic_handling (#295)
          capped_low_middle ~ middle_sir,

          # "lenient" for any cap: force S/R, or I/SDD if there is no S category
          capped_mic_handling == "lenient" &
            as.character(input_original) %like% "^[<]=?[0-9]" &
            no_S_category & has_R_category
          ~ middle_sir,
          capped_mic_handling == "lenient" &
            as.character(input_original) %like% "^[<]=?[0-9]" &
            has_S_category
          ~ as.sir("S"),
          capped_mic_handling == "lenient" &
            as.character(input_original) %like% "^[>]=?[0-9]" &
            has_R_category
          ~ as.sir("R"),

          # "standard" for < and >: force S/R, or I/SDD if there is no S category
          capped_mic_handling == "standard" &
            as.character(input_original) %like% "^[<][0-9]" &
            no_S_category & has_R_category
          ~ middle_sir,
          capped_mic_handling == "standard" &
            as.character(input_original) %like% "^[<][0-9]" &
            has_S_category
          ~ as.sir("S"),
          capped_mic_handling == "standard" &
            as.character(input_original) %like% "^[>][0-9]" &
            has_R_category
          ~ as.sir("R"),

          # "conservative" for < and >: NI if the true MIC could be on either side of a breakpoint
          capped_mic_handling == "conservative" &
            as.character(input_original) %like% "^[<][0-9]" &
            as.double(input_clean) > breakpoints_current$breakpoint_S
          ~ as.sir("NI"),
          capped_mic_handling == "conservative" &
            as.character(input_original) %like% "^[>][0-9]" &
            as.double(input_clean) < breakpoints_current$breakpoint_R
          ~ as.sir("NI"),

          # both "conservative" and standard": only NI for <= and >= when the true MIC could be at either side of a breakpoint
          capped_mic_handling %in% c("conservative", "standard") &
            as.character(input_original) %like% "^<=[0-9]" &
            as.double(input_clean) > breakpoints_current$breakpoint_S
          ~ as.sir("NI"),
          capped_mic_handling %in% c("conservative", "standard") &
            as.character(input_original) %like% "^>=[0-9]" &
            as.double(input_clean) <= breakpoints_current$breakpoint_R
          ~ as.sir("NI"),

          # otherwise: the normal (uncapped or ignored) interpretation
          input_clean <= breakpoints_current$breakpoint_S ~ as.sir("S"),
          # standard data: EUCAST open interval (>), CLSI closed interval (>=)
          !custom_breakpoints_set & guideline_current %like% "EUCAST" & input_clean > breakpoints_current$breakpoint_R ~ as.sir("R"),
          !custom_breakpoints_set & guideline_current %like% "CLSI" & input_clean >= breakpoints_current$breakpoint_R ~ as.sir("R"),
          # custom reference_data: always EUCAST open interval (>), regardless of guideline name
          custom_breakpoints_set & input_clean > breakpoints_current$breakpoint_R ~ as.sir("R"),

          # return "I" or "SDD" when breakpoints are in the middle
          !is.na(breakpoints_current$breakpoint_S) & !is.na(breakpoints_current$breakpoint_R) & breakpoints_current$is_SDD == TRUE ~ as.sir("SDD"),
          !is.na(breakpoints_current$breakpoint_S) & !is.na(breakpoints_current$breakpoint_R) & breakpoints_current$is_SDD == FALSE ~ as.sir("I"),

          # and NA otherwise
          TRUE ~ NA_sir_
        )
      } else if (method == "disk") {
        new_sir <- case_when_AMR(
          is.na(input_clean) ~ NA_sir_,
          as.double(input_clean) >= as.double(breakpoints_current$breakpoint_S) ~ as.sir("S"),
          # standard data: EUCAST open interval (<), CLSI closed interval (<=)
          !custom_breakpoints_set & guideline_current %like% "EUCAST" & as.double(input_clean) < as.double(breakpoints_current$breakpoint_R) ~ as.sir("R"),
          !custom_breakpoints_set & guideline_current %like% "CLSI" & as.double(input_clean) <= as.double(breakpoints_current$breakpoint_R) ~ as.sir("R"),
          # custom reference_data: always EUCAST open interval (<), regardless of guideline name
          custom_breakpoints_set & as.double(input_clean) < as.double(breakpoints_current$breakpoint_R) ~ as.sir("R"),
          # return "I" or "SDD" when breakpoints are in the middle
          !is.na(breakpoints_current$breakpoint_S) & !is.na(breakpoints_current$breakpoint_R) & breakpoints_current$is_SDD == TRUE ~ as.sir("SDD"),
          !is.na(breakpoints_current$breakpoint_S) & !is.na(breakpoints_current$breakpoint_R) & breakpoints_current$is_SDD == FALSE ~ as.sir("I"),
          # and NA otherwise
          TRUE ~ NA_sir_
        )
      }

      # rewrite S/R to WT/NWT if needed
      if (isTRUE(as_wt_nwt)) {
        new_sir[new_sir == "S"] <- "WT"
        new_sir[new_sir == "R"] <- "NWT"
      }

      # write to verbose output
      notes_current <- gsub("\n\n", "\n", trimws2(notes_current), fixed = TRUE)
      notes_current[notes_current == ""] <- NA_character_
      out <- data.frame(
        # recycling 1 to 2 rows does not always seem to work, which is why vectorise_log_entry() was added
        datetime = vectorise_log_entry(Sys.time(), length(rows)),
        index = rows,
        method = vectorise_log_entry(method_coerced, length(rows)),
        ab_given = vectorise_log_entry(ab.bak[match(ab_current, df$ab)][1], length(rows)),
        mo_given = vectorise_log_entry(mo.bak[match(mo_current, df$mo)][1], length(rows)),
        host_given = vectorise_log_entry(host.bak[match(host_current, df$host)][1], length(rows)),
        input_given = vectorise_log_entry(as.character(input_original), length(rows)),
        ab = vectorise_log_entry(breakpoints_current[, "ab_stored", drop = TRUE], length(rows)),
        mo = vectorise_log_entry(breakpoints_current[, "mo", drop = TRUE], length(rows)),
        host = vectorise_log_entry(breakpoints_current[, "host", drop = TRUE], length(rows)),
        input = vectorise_log_entry(as.character(input_clean), length(rows)),
        outcome = vectorise_log_entry(as.sir(new_sir), length(rows)),
        notes = font_stripstyle(notes_current),
        guideline = vectorise_log_entry(guideline_current, length(rows)),
        ref_table = vectorise_log_entry(breakpoints_current[, "ref_tbl", drop = TRUE], length(rows)),
        uti = vectorise_log_entry(breakpoints_current[, "uti", drop = TRUE], length(rows)),
        breakpoint_S_R = vectorise_log_entry(breakpoint_S_R_published, length(rows)),
        site = vectorise_log_entry(breakpoints_current[, "site", drop = TRUE], length(rows)),
        stringsAsFactors = FALSE
      )
      out <- subset(out, !is.na(input_given))
      AMR_env$sir_interpretation_history <- rbind_AMR(AMR_env$sir_interpretation_history, out)
    }

    notes <- c(notes, notes_current)
    df[rows, "result"] <- new_sir
  }

  close(p)
  # printing messages
  if (isTRUE(info)) {
    if (has_progress_bar == TRUE) {
      # the progress bar has overwritten the intro text, so:
      message_(intro_txt, appendLF = FALSE, as_note = FALSE)
    }
    notes <- notes[!trimws2(notes) %in% c("", NA_character_)]
    if (length(notes) > 0) {
      if (isTRUE(rise_warning)) {
        message_(font_rose_bg("\u00a0WARNING\u00a0"), as_note = FALSE)
      } else {
        message_(font_yellow_bg("\u00a0NOTE\u00a0"), as_note = FALSE)
      }
      notes <- unique(notes)
      # if (isTRUE(verbose) || length(notes) == 1 || NROW(AMR_env$sir_interpretation_history) == 0) {
      if (isTRUE(verbose)) {
        for (i in seq_along(notes)) {
          message_(notes[i], as_note = FALSE)
        }
      } else {
        # message_(word_wrap("\u00a0\u00a0", AMR_env$bullet_icon, " There were multiple notes. Print or View `sir_interpretation_history()` to examine them, or use `as.sir(..., verbose = TRUE)` next time to directly print them here.", add_fn = font_black))
      }
    } else {
      message_(font_green_bg("\u00a0OK\u00a0"), as_note = FALSE)
    }
  }

  if (length(missing_in_source) > 0) {
    missing_in_source_ab <- unique(missing_in_source_ab)
    warning_(
      "in {.help [{.fun as.sir}](AMR::as.sir)}: ", length(missing_in_source), " result", ifelse(length(missing_in_source) > 1, "s", ""),
      " for ", vector_and(paste0(ab_name(missing_in_source_ab, language = NULL, tolower = TRUE), " (", missing_in_source_ab, ")"), quotes = FALSE),
      " returned NA, since Enterobacterales cannot be interpreted using ",
      vector_and(sort(unique(missing_in_source)), quotes = FALSE),
      ". The CLSI breakpoints for Enterobacterales before 2020 are missing from the source of the breakpoints (WHONET AMRIE). Use CLSI 2020 or later, or EUCAST, instead. See {.url https://github.com/msberends/AMR/issues/335}.",
      call = FALSE
    )
  }

  load_mo_uncertainties(metadata_mo)

  # reorder AMR_env$sir_interpretation_history to get a clean ordering on index
  old_part <- AMR_env$sir_interpretation_history[seq_len(current_sir_interpretation_history), , drop = FALSE]
  new_part <- AMR_env$sir_interpretation_history[c((current_sir_interpretation_history + 1):NROW(AMR_env$sir_interpretation_history)), , drop = FALSE]
  new_part <- new_part[order(new_part$index), , drop = FALSE]
  AMR_env$sir_interpretation_history <- rbind_AMR(old_part, new_part)

  df$result
}

#' @rdname as.sir
#' @param clean A [logical] to indicate whether previously stored results should be forgotten after returning the 'logbook' with results.
#' @export
sir_interpretation_history <- function(clean = FALSE) {
  meet_criteria(clean, allow_class = "logical", has_length = 1)
  out <- AMR_env$sir_interpretation_history
  out <- out[which(!is.na(out$datetime)), , drop = FALSE]
  out$outcome <- as.sir(out$outcome)
  out$site <- as.character(out$site)
  if (isTRUE(clean)) {
    AMR_env$sir_interpretation_history <- AMR_env$sir_interpretation_history[0, , drop = FALSE]
  }
  if (pkg_is_available("tibble")) {
    out <- import_fn("as_tibble", "tibble")(out)
  }
  as_original_data_class(out, class(out), extra_class = "sir_log")
}

#' @method print sir_log
#' @export
#' @noRd
print.sir_log <- function(x, ...) {
  if (NROW(x) == 0) {
    message_("No results to print. First run {.help [{.fun as.sir}](AMR::as.sir)} on MIC values or disk diffusion zones (or on a {.cls data.frame} containing any of these) to print a 'logbook' data set here.")
    return(invisible(NULL))
  }
  class(x) <- class(x)[class(x) != "sir_log"]
  print(x, ...)
}

# this prevents the requirement for putting the dependency in Imports:
#' @rawNamespace if(getRversion() >= "3.0.0") S3method(pillar::pillar_shaft, sir)
pillar_shaft.sir <- function(x, ...) {
  out <- trimws(format(x))
  if (has_colour()) {
    # colours will anyway not work when has_colour() == FALSE,
    # but then the indentation should also not be applied
    out[is.na(x)] <- pillar::style_subtle("  NA")
    out[x == "S"] <- font_green_bg("  S  ") # has font_black internally
    out[x == "SDD"] <- font_green_lighter_bg(" SDD ") # has font_black internally
    if (getOption("AMR_guideline", "EUCAST")[1] %like% "EUCAST") {
      out[x == "I"] <- font_green_lighter_bg("  I  ") # has font_black internally
    } else {
      out[x == "I"] <- font_orange_bg("  I  ") # has font_black internally
    }
    out[x == "R"] <- font_rose_bg("  R  ") # has font_black internally
    out[x == "NI"] <- font_grey_bg(font_black("  NI ", adapt = FALSE))
    out[x == "WT"] <- font_green_bg("  WT ") # has font_black internally
    out[x == "NWT"] <- font_rose_bg(" NWT ") # has font_black internally
    out[x == "NS"] <- font_rose_bg("  NS ") # has font_black internally
  }
  create_pillar_column(out, align = "left", width = 5)
}

# this prevents the requirement for putting the dependency in Imports:
#' @rawNamespace if(getRversion() >= "3.0.0") S3method(pillar::type_sum, sir)
type_sum.sir <- function(x, ...) {
  "sir"
}

# this prevents the requirement for putting the dependency in Imports:
#' @rawNamespace if(getRversion() >= "3.0.0") S3method(cleaner::freq, sir)
freq.sir <- function(x, ...) {
  x_name <- deparse(substitute(x))
  x_name <- gsub(".*[$]", "", x_name)
  if (x_name %in% c("x", ".")) {
    # try again going through system calls
    x_name <- stats::na.omit(vapply(
      FUN.VALUE = character(1),
      sys.calls(),
      function(call) {
        call_txt <- as.character(call)
        ifelse(call_txt[1] %like% "freq$", call_txt[length(call_txt)], character(0))
      }
    ))[1L]
  }
  ab <- suppressMessages(suppressWarnings(as.ab(x_name, info = FALSE)))
  digits <- list(...)$digits
  if (is.null(digits)) {
    digits <- 2
  }
  if (!is.na(ab)) {
    cleaner::freq.default(
      x = x, ...,
      .add_header = list(
        Drug = paste0(ab_name(ab, language = NULL, info = FALSE), " (", ab, ", ", paste(ab_atc(ab, info = FALSE), collapse = "/"), ")"),
        `Drug group` = ab_group(ab, language = NULL),
        `%SI` = trimws(percentage(susceptibility(x, minimum = 0, as_percent = FALSE),
          digits = digits
        ))
      )
    )
  } else {
    cleaner::freq.default(
      x = x, ...,
      .add_header = list(
        `%SI` = trimws(percentage(susceptibility(x, minimum = 0, as_percent = FALSE),
          digits = digits
        ))
      )
    )
  }
}

# this prevents the requirement for putting the dependency in Imports:
#' @rawNamespace if(getRversion() >= "3.0.0") S3method(skimr::get_skimmers, sir)
get_skimmers.sir <- function(column) {
  # TODO #170: add details about guideline here
  skimr::sfl(
    skim_type = "sir",
    # guideline = function(x) "EUCAST 2026", # or "Multiple"
    # origin = function(x) "MIC", # or "Multiple"
    count_S = count_S,
    count_I = count_I,
    count_R = count_R,
    prop_S = ~ round(proportion_S(., minimum = 0) * 100, 1),
    prop_I = ~ round(proportion_I(., minimum = 0) * 100, 1),
    prop_R = ~ round(proportion_R(., minimum = 0) * 100, 1),
    hist = ~ skimr::inline_hist(as.double(stats::na.omit(.)), 3)
  )
}

#' @method print sir
#' @export
#' @noRd
print.sir <- function(x, ...) {
  x_name <- deparse(substitute(x))
  cat(format_inline_("Class {.cls sir}\n"))
  # TODO #170: print interpretation details from attributes
  # if (!is.null(attributes(x)$guideline) && !all(is.na(attributes(x)$guideline))) {
  #   cat(font_blue(word_wrap("These values were interpreted using ",
  #                           font_bold(vector_and(attributes(x)$guideline, quotes = FALSE)),
  #                           " based on ",
  #                           vector_and(attributes(x)$method, quotes = FALSE),
  #                           " values. ",
  #                           "Use `sir_interpretation_history(", x_name, ")` to return a full logbook.")))
  #   cat("\n")
  # }
  print(as.character(x), quote = FALSE)
}


#' @method as.double sir
#' @export
as.double.sir <- function(x, ...) {
  dbls <- rep(NA_real_, length(x))
  dbls[x %in% c("S", "WT")] <- 1
  dbls[x %in% c("I", "SDD")] <- 2
  dbls[x %in% c("R", "NWT", "NS")] <- 3
  dbls
}

#' @method droplevels sir
#' @export
#' @noRd
droplevels.sir <- function(x, exclude = if (any(is.na(levels(x)))) NULL else NA, ...) {
  x <- droplevels.factor(x, exclude = exclude, ...)
  class(x) <- c("sir", "ordered", "factor")
  x
}

#' @method summary sir
#' @export
#' @noRd
summary.sir <- function(object, ...) {
  x <- object
  n <- sum(!is.na(x))
  S <- sum(x == "S", na.rm = TRUE)
  SDD <- sum(x == "SDD", na.rm = TRUE)
  I <- sum(x == "I", na.rm = TRUE)
  R <- sum(x == "R", na.rm = TRUE)
  NI <- sum(x == "NI", na.rm = TRUE)
  pad <- function(x) {
    if (is.na(x)) {
      return("??")
    }
    if (x == "0%") {
      x <- " 0.0%"
    }
    if (nchar(x) < 5) {
      x <- paste0(rep(" ", 5 - nchar(x)), x)
    }
    x
  }
  value <- c(
    "Class" = "sir",
    "%S" = paste0(pad(percentage(S / n, digits = 1)), " (n=", S, ")"),
    "%SDD" = paste0(pad(percentage(SDD / n, digits = 1)), " (n=", SDD, ")"),
    "%I" = paste0(pad(percentage(I / n, digits = 1)), " (n=", I, ")"),
    "%R" = paste0(pad(percentage(R / n, digits = 1)), " (n=", R, ")"),
    "%NI" = paste0(pad(percentage(NI / n, digits = 1)), " (n=", NI, ")")
  )
  class(value) <- c("summaryDefault", "table")
  value
}

#' @method [<- sir
#' @export
#' @noRd
"[<-.sir" <- function(i, j, ..., value) {
  value <- as.sir(value)
  y <- NextMethod()
  attributes(y) <- attributes(i)
  y
}
#' @method [[<- sir
#' @export
#' @noRd
"[[<-.sir" <- function(i, j, ..., value) {
  value <- as.sir(value)
  y <- NextMethod()
  attributes(y) <- attributes(i)
  y
}
#' @method c sir
#' @export
#' @noRd
c.sir <- function(...) {
  lst <- list(...)

  # TODO #170: retrieve attributes of all elements
  # guideline <- vapply(FUN.VALUE = character(1), lst, function(x) attributes(x)$guideline %||% NA_character_)
  # mo <- vapply(FUN.VALUE = character(1), lst, function(x) attributes(x)$mo %||% NA_character_)
  # ab <- vapply(FUN.VALUE = character(1), lst, function(x) attributes(x)$ab %||% NA_character_)
  # method <- vapply(FUN.VALUE = character(1), lst, function(x) attributes(x)$method %||% NA_character_)
  # ref_tbl <- vapply(FUN.VALUE = character(1), lst, function(x) attributes(x)$ref_tbl %||% NA_character_)
  # ref_breakpoints <- vapply(FUN.VALUE = character(1), lst, function(x) attributes(x)$ref_breakpoints %||% NA_character_)

  out <- as.sir(unlist(lapply(list(...), as.character)))

  # TODO #170: restore attributes on the combined result
  # if (!all(is.na(guideline))) {
  #   attributes(out)$guideline <- guideline
  #   attributes(out)$mo <- mo
  #   attributes(out)$ab <- ab
  #   attributes(out)$method <- method
  #   attributes(out)$ref_tbl <- ref_tbl
  #   attributes(out)$ref_breakpoints <- ref_breakpoints
  # }

  out
}

#' @method unique sir
#' @export
#' @noRd
unique.sir <- function(x, incomparables = FALSE, ...) {
  y <- NextMethod()
  attributes(y) <- attributes(x)
  y
}

#' @method rep sir
#' @export
#' @noRd
rep.sir <- function(x, ...) {
  y <- NextMethod()
  attributes(y) <- attributes(x)
  y
}

#' @method Ops sir
#' @export
#' @noRd
Ops.sir <- function(e1, e2) {
  comparison_ops <- c("==", "!=", "<", ">", "<=", ">=")
  if (nargs() == 2 && .Generic %in% comparison_ops) {
    # coerce both sides to the current sir structure (identical levels),
    # after which comparing the integer codes is exact, including ordering
    e1 <- as.sir(e1)
    e2 <- as.sir(e2)
    return(get(.Generic, mode = "function")(as.integer(e1), as.integer(e2)))
  }
  NextMethod()
}

#' @rawNamespace if(getRversion() >= "4.3.0") S3method(chooseOpsMethod, sir)
#' @exportS3Method NULL
#' @noRd
chooseOpsMethod.sir <- function(x, y, mx, my, cl, reverse) {
  TRUE
}

coerce_reference_data_columns <- function(x) {
  ref <- AMR::clinical_breakpoints
  for (col in names(ref)) {
    col_ref <- ref[[col]]
    col_x <- x[[col]]
    if (identical(class(col_ref), class(col_x))) next
    if (col == "mo") {
      x[[col]] <- suppressMessages(as.mo(col_x))
    } else if (col == "ab") {
      x[[col]] <- suppressMessages(as.ab(col_x))
    } else if (is.character(col_ref)) {
      x[[col]] <- as.character(col_x)
    } else if (is.numeric(col_ref)) {
      x[[col]] <- as.double(col_x)
    } else if (is.logical(col_ref)) {
      x[[col]] <- as.logical(col_x)
    }
  }
  x
}

check_reference_data <- function(reference_data, .call_depth) {
  if (!identical(reference_data, AMR::clinical_breakpoints)) {
    if (!all(names(AMR::clinical_breakpoints) == names(reference_data))) {
      stop_("{.arg reference_data} must have the same column names as the {.help [clinical_breakpoints](AMR::clinical_breakpoints)} data set.", call = .call_depth)
    }
    # coerce mo, ab, and other columns to the expected types where possible
    reference_data <- coerce_reference_data_columns(reference_data)
    class_sir <- vapply(FUN.VALUE = character(1), AMR::clinical_breakpoints, function(x) paste0("<", class(x), ">", collapse = " and "))
    class_ref <- vapply(FUN.VALUE = character(1), reference_data, function(x) paste0("<", class(x), ">", collapse = " and "))
    if (!all(class_sir == class_ref)) {
      bad_col <- names(class_ref[class_sir != class_ref][1])
      bad_cls <- gsub("<|>", "", class_ref[class_sir != class_ref][1])
      exp_cls <- gsub("<|>", "", class_sir[class_sir != class_ref][1])
      stop_("{.arg reference_data} must be the same structure as the {.help [clinical_breakpoints](AMR::clinical_breakpoints)} data set. Column ", paste0("{.field ", font_bold(bad_col, collapse = NULL), "}"), " is of class ", paste0("{.cls ", bad_cls, "}"), ", but should be of class ", paste0("{.cls ", exp_cls, "}"), call = .call_depth)
    }
  }
  reference_data
}
