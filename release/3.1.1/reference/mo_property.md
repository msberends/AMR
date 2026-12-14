# Get Properties of a Microorganism

Use these functions to return a specific property of a microorganism
based on the latest accepted taxonomy. All input values will be
evaluated internally with
[`as.mo()`](https://amr-for-r.org/release/3.1.1/reference/as.mo.md),
which makes it possible to use microbial abbreviations, codes and names
as input. See *Examples*.

## Usage

``` r
mo_name(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_fullname(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_shortname(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_subspecies(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_species(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_genus(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_family(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_order(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_class(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_phylum(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_kingdom(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_domain(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_type(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_status(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_pathogenicity(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_gramstain(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  add_morphology = FALSE,
  ...
)

mo_is_gram_negative(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_is_gram_positive(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_is_yeast(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_is_intrinsic_resistant(
  x,
  ab,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_oxygen_tolerance(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_is_anaerobic(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_morphology(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_snomed(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_ref(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_authors(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_year(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_lpsn(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_mycobank(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_gbif(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_rank(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_taxonomy(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_synonyms(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_current(x, language = get_AMR_locale(), ...)

mo_group_members(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_info(
  x,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_url(
  x,
  open = FALSE,
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)

mo_property(
  x,
  property = "fullname",
  language = get_AMR_locale(),
  keep_synonyms = getOption("AMR_keep_synonyms", FALSE),
  ...
)
```

## Arguments

- x:

  Any [character](https://rdrr.io/r/base/character.html) (vector) that
  can be coerced to a valid microorganism code with
  [`as.mo()`](https://amr-for-r.org/release/3.1.1/reference/as.mo.md).
  Can be left blank for auto-guessing the column containing
  microorganism codes if used in a data set, see *Examples*.

- language:

  Language to translate text like "no growth", which defaults to the
  system language (see
  [`get_AMR_locale()`](https://amr-for-r.org/release/3.1.1/reference/translate.md)).

- keep_synonyms:

  A [logical](https://rdrr.io/r/base/logical.html) to indicate if
  outdated, previously valid taxonomic names must be preserved and not
  be corrected to currently accepted names. Do note that the term
  "synonym" is in this case jargon from the field of microbial
  taxonomy - it is not in place to denote that e.g. "Streptococcus Group
  A" is a synonym of *S. pyogenes*. Though this is practically the case,
  taxonomically it is not as "Streptococcus Group A" is not even a valid
  taxonomic name.

  The default is `FALSE`, which will return a note if outdated taxonomic
  names were processed. The default can be set with the package option
  [`AMR_keep_synonyms`](https://amr-for-r.org/release/3.1.1/reference/AMR-options.md),
  i.e. `options(AMR_keep_synonyms = TRUE)` or
  `options(AMR_keep_synonyms = FALSE)`.

- ...:

  Other arguments passed on to
  [`as.mo()`](https://amr-for-r.org/release/3.1.1/reference/as.mo.md),
  such as 'minimum_matching_score', 'ignore_pattern', and
  'remove_from_input'.

- add_morphology:

  a [logical](https://rdrr.io/r/base/logical.html) to indicate whether
  the morphology (from `mo_morphology()`) should be added to the Gram
  stain result, e.g. `"Gram-negative rods"` instead of
  `"Gram-negative"`. The default is `FALSE`. A morphology that is not
  confirmed for the species but extrapolated from its genus is marked as
  such, e.g. `"Gram-negative rods (presumed)"`. The result is translated
  as a whole, so that word order and inflection follow the language.

- ab:

  Any (vector of) text that can be coerced to a valid antibiotic drug
  code with
  [`as.ab()`](https://amr-for-r.org/release/3.1.1/reference/as.ab.md).

- open:

  Browse the URL using
  [`browseURL()`](https://rdrr.io/r/utils/browseURL.html).

- property:

  One of the column names of the
  [microorganisms](https://amr-for-r.org/release/3.1.1/reference/microorganisms.md)
  data set: `"mo"`, `"fullname"`, `"status"`, `"domain"`, `"kingdom"`,
  `"phylum"`, `"class"`, `"order"`, `"family"`, `"genus"`, `"species"`,
  `"subspecies"`, `"rank"`, `"ref"`, `"oxygen_tolerance"`,
  `"morphology"`, `"source"`, `"lpsn"`, `"lpsn_parent"`,
  `"lpsn_renamed_to"`, `"mycobank"`, `"mycobank_parent"`,
  `"mycobank_renamed_to"`, `"gbif"`, `"gbif_parent"`,
  `"gbif_renamed_to"`, `"prevalence"`, or `"snomed"`, or must be
  `"shortname"`.

## Value

- An [integer](https://rdrr.io/r/base/integer.html) in case of
  `mo_year()`

- An [ordered factor](https://rdrr.io/pkg/data.table/man/fctr.html) in
  case of `mo_pathogenicity()`

- A [list](https://rdrr.io/r/base/list.html) in case of `mo_taxonomy()`,
  `mo_synonyms()`, `mo_snomed()`, and `mo_info()`

- A [logical](https://rdrr.io/r/base/logical.html) in case of
  `mo_is_anaerobic()`, `mo_is_gram_negative()`, `mo_is_gram_positive()`,
  `mo_is_intrinsic_resistant()`, and `mo_is_yeast()`

- A named [character](https://rdrr.io/r/base/character.html) in case of
  `mo_synonyms()` and `mo_url()`

- A [character](https://rdrr.io/r/base/character.html) in all other
  cases

## Details

All functions will, at default, **not** keep old taxonomic properties,
as synonyms are automatically replaced with the current taxonomy. Take
for example *Enterobacter aerogenes*, which was initially named in 1960
but renamed to *Klebsiella aerogenes* in 2017:

- `mo_genus("Enterobacter aerogenes")` will return `"Klebsiella"` (with
  a note about the renaming)

- `mo_genus("Enterobacter aerogenes", keep_synonyms = TRUE)` will return
  `"Enterobacter"` (with a once-per-session warning that the name is
  outdated)

- `mo_ref("Enterobacter aerogenes")` will return
  `"Tindall et al., 2017"` (with a note about the renaming)

- `mo_ref("Enterobacter aerogenes", keep_synonyms = TRUE)` will return
  `"Hormaeche et al., 1960"` (with a once-per-session warning that the
  name is outdated)

`mo_ref()` returns the abbreviated authority of the nomenclatural act
that created the queried name combination. When `keep_synonyms = FALSE`
(default), this is the authority of the currently accepted name. When
`keep_synonyms = TRUE`, this is the authority under which the queried
(possibly outdated) name was published. Emendations (changes to the
species description without a name change) are not reflected; only the
combination or original description authority is returned.

The short name (`mo_shortname()`) returns the first character of the
genus and the full species, such as `"E. coli"`, for species and
subspecies. Exceptions are *Salmonella* serovars, which return the
serovar (such as `"S. Typhi"`), and abbreviations of staphylococci (such
as *"CoNS"*, Coagulase-Negative Staphylococci) and beta-haemolytic
streptococci (such as *"GBS"*, Group B Streptococci). Please bear in
mind that e.g. *E. coli* could mean *Escherichia coli* (domain of
Bacteria) as well as *Entamoeba coli* (domain of Protozoa). Returning to
the full name will be done using
[`as.mo()`](https://amr-for-r.org/release/3.1.1/reference/as.mo.md)
internally, giving priority to bacteria and human pathogens, i.e.
`"E. coli"` will always be considered *Escherichia coli*. As a result,
`mo_fullname(mo_shortname("Entamoeba coli"))` returns
`"Escherichia coli"`.

Following the formal introduction of the new kingdom rank into
prokaryotic nomenclature in 2024
([doi:10.1099/ijsem.0.006242](https://doi.org/10.1099/ijsem.0.006242) ),
`mo_kingdom()` and `mo_domain()` return different results for bacteria
and archaea: `mo_kingdom()` returns the new formal kingdom (e.g.
"Pseudomonadati", "Bacillati"), while `mo_domain()` returns the new
domain (e.g. "Bacteria", "Archaea"). For non-prokaryotic organisms, both
functions return identical results.

Determination of human pathogenicity (`mo_pathogenicity()`) is strongly
based on Bartlett *et al.* (2022,
[doi:10.1099/mic.0.001269](https://doi.org/10.1099/mic.0.001269) ). This
function returns a
[factor](https://rdrr.io/pkg/data.table/man/fctr.html) with the levels
*Pathogenic*, *Potentially pathogenic*, *Non-pathogenic*, and *Unknown*.

Determination of the Gram stain (`mo_gramstain()` is based on the
taxonomic domain and phylum. Originally, Cavalier-Smith defined the
so-called subkingdoms Negibacteria and Posibacteria (2002,
[doi:10.1099/00207713-52-1-7](https://doi.org/10.1099/00207713-52-1-7)
), and only considered these phyla as Posibacteria: Actinobacteria,
Chloroflexi, Firmicutes, and Tenericutes. These phyla were later renamed
to Actinomycetota, Chloroflexota, Bacillota, and Mycoplasmatota (2021,
[doi:10.1099/ijsem.0.005056](https://doi.org/10.1099/ijsem.0.005056) ).
Bacteria in these phyla are considered Gram-positive in this `AMR`
package, except for members of the class Negativicutes (within phylum
Bacillota) which are Gram-negative. All other bacteria are considered
Gram-negative. Species outside the kingdom of Bacteria will return a
value `NA`. Functions `mo_is_gram_negative()` and
`mo_is_gram_positive()` always return `TRUE` or `FALSE` (or `NA` when
the input is `NA` or the MO code is `UNKNOWN`), thus always return
`FALSE` for species outside the taxonomic kingdom of Bacteria.

Determination of yeasts (`mo_is_yeast()`) is based on the taxonomic
domain and class. *Budding yeasts* are yeasts that reproduce asexually
through a process called budding, where a new cell develops from a small
protrusion on the parent cell. Taxonomically, these are members of the
phylum Ascomycota, class Saccharomycetes (also called Hemiascomycetes)
or Pichiomycetes. *True yeasts* quite specifically refers to yeasts in
the underlying order Saccharomycetales (such as *Saccharomyces
cerevisiae*). Thus, for all microorganisms that are member of the
taxonomic class Saccharomycetes or Pichiomycetes, the function will
return `TRUE`. It returns `FALSE` otherwise (or `NA` when the input is
`NA` or the MO code is `UNKNOWN`).

Determination of intrinsic resistance (`mo_is_intrinsic_resistant()`) is
based on the
[intrinsic_resistant](https://amr-for-r.org/release/3.1.1/reference/intrinsic_resistant.md)
data set, which is based on ['EUCAST Expected Resistant Phenotypes'
v1.2](https://www.eucast.org/bacteria/important-additional-information/expert-rules/)
(2023). The `mo_is_intrinsic_resistant()` function can be vectorised
over both argument `x` (input for microorganisms) and `ab` (input for
antimicrobials).

Determination of both bacterial oxygen tolerance
(`mo_oxygen_tolerance()`) and morphology (`mo_morphology()`) are based
on BacDive, see *Source*. The function `mo_is_anaerobic()` only returns
`TRUE` if the oxygen tolerance is `"anaerobe"`, indicating an obligate
anaerobic species or genus. It always returns `FALSE` for species
outside the taxonomic domain of Bacteria.

The function `mo_url()` will return the direct URL to the online
database entry, which also shows the scientific reference of the
concerned species. [This MycoBank URL](https://www.mycobank.org) is used
for fungi wherever available , [this LPSN URL](https://www.mycobank.org)
for bacteria wherever available, and [this GBIF
link](https://www.gbif.org) otherwise.

SNOMED codes (`mo_snomed()`) was last updated on 16th of July, 2024. See
*Source* and the
[microorganisms](https://amr-for-r.org/release/3.1.1/reference/microorganisms.md)
data set for more info.

Old taxonomic names (so-called 'synonyms') can be retrieved with
`mo_synonyms()` (which will have the scientific reference as
[name](https://rdrr.io/r/base/names.html)), the current taxonomic name
can be retrieved with `mo_current()`. Both functions return full names.

All output [will be
translated](https://amr-for-r.org/release/3.1.1/reference/translate.md)
where possible.

## Matching Score for Microorganisms

This function uses
[`as.mo()`](https://amr-for-r.org/release/3.1.1/reference/as.mo.md)
internally, which uses an advanced algorithm to translate arbitrary user
input to valid taxonomy using a so-called matching score. You can read
about this public algorithm on the [MO matching score
page](https://amr-for-r.org/release/3.1.1/reference/mo_matching_score.md).

## Source

- Berends MS *et al.* (2022). **AMR: An R Package for Working with
  Antimicrobial Resistance Data**. *Journal of Statistical Software*,
  104(3), 1-31;
  [doi:10.18637/jss.v104.i03](https://doi.org/10.18637/jss.v104.i03)

- Freese, HM *et al.* (2026). **TYGS and LPSN in 2025: a Global Core
  Biodata Resource for genome-based classification and nomenclature of
  prokaryotes within DSMZ Digital Diversity.** Nucleic Acids Research,
  54, D884–D891;
  [doi:10.1093/nar/gkaf1110](https://doi.org/10.1093/nar/gkaf1110) .
  Accessed from <https://lpsn.dsmz.de> on 5th of October, 2026.

- Vincent, R *et al* (2013). **MycoBank gearing up for new horizons.**
  IMA Fungus, 4(2), 371-9;
  [doi:10.5598/imafungus.2013.04.02.16](https://doi.org/10.5598/imafungus.2013.04.02.16)
  . Accessed from <https://www.mycobank.org> on 7th of January, 2026.

- Banki, O. *et al.* (2026). Catalogue of Life (2026-04-18 XR).
  Catalogue of Life Foundation, Amsterdam, Netherlands.
  [doi:10.48580/dgxjw](https://doi.org/10.48580/dgxjw) . Accessed from
  <https://www.gbif.org> on 30th of April, 2026.

- Reimer, LC *et al.* (2022). ***BacDive* in 2022: the knowledge base
  for standardized bacterial and archaeal data.** Nucleic Acids Res.,
  50(D1):D741-D74;
  [doi:10.1093/nar/gkab961](https://doi.org/10.1093/nar/gkab961) .
  Accessed from <https://bacdive.dsmz.de> on 5th of October, 2026.

- Public Health Information Network Vocabulary Access and Distribution
  System (PHIN VADS). US Edition of SNOMED CT from 1 September 2020.
  Value Set Name 'Microorganism', OID 2.16.840.1.114222.4.11.1009 (v12).
  URL: <https://www.cdc.gov/phin/php/phinvads/>

- Bartlett A *et al.* (2022). **A comprehensive list of bacterial
  pathogens infecting humans** *Microbiology* 168:001269;
  [doi:10.1099/mic.0.001269](https://doi.org/10.1099/mic.0.001269)

## Download Our Reference Data

All reference data sets in the AMR package - including information on
microorganisms, antimicrobials, and clinical breakpoints - are freely
available for download in multiple formats: R, MS Excel, Apache Feather,
Apache Parquet, SPSS, and Stata.

For maximum compatibility, we also provide machine-readable,
tab-separated plain text files suitable for use in any software,
including laboratory information systems.

Visit [our website for direct download
links](https://amr-for-r.org/articles/datasets.html), or explore the
actual files in [our GitHub
repository](https://github.com/msberends/AMR/tree/main/data-raw/datasets).

## See also

Data set
[microorganisms](https://amr-for-r.org/release/3.1.1/reference/microorganisms.md)

## Examples

``` r
# taxonomic tree -----------------------------------------------------------

mo_domain("Klebsiella pneumoniae")
mo_kingdom("Klebsiella pneumoniae")
mo_phylum("Klebsiella pneumoniae")
mo_class("Klebsiella pneumoniae")
mo_order("Klebsiella pneumoniae")
mo_family("Klebsiella pneumoniae")
mo_genus("Klebsiella pneumoniae")
mo_species("Klebsiella pneumoniae")
mo_subspecies("Klebsiella pneumoniae")

# all in one go
mo_taxonomy("Klebsiella pneumoniae")

# full names and short names -----------------------------------------------

mo_name("Klebsiella pneumoniae")
mo_fullname("Klebsiella pneumoniae")
mo_shortname("Klebsiella pneumoniae")


# other properties ---------------------------------------------------------

mo_morphology("Klebsiella pneumoniae")
mo_gramstain("Klebsiella pneumoniae")
mo_gramstain("Klebsiella pneumoniae", add_morphology = TRUE)
mo_pathogenicity("Klebsiella pneumoniae")
mo_snomed("Klebsiella pneumoniae")
mo_type("Klebsiella pneumoniae")
mo_rank("Klebsiella pneumoniae")
mo_url("Klebsiella pneumoniae")
mo_is_yeast(c("Candida", "Trichophyton", "Klebsiella"))

mo_group_members("Streptococcus group A")
mo_group_members(c(
  "Streptococcus group A",
  "Streptococcus group C",
  "Streptococcus group G",
  "Streptococcus group L"
))


# scientific reference -----------------------------------------------------

mo_ref("Klebsiella aerogenes")
mo_authors("Klebsiella aerogenes")
mo_year("Klebsiella aerogenes")
mo_synonyms("Klebsiella aerogenes")
mo_lpsn("Klebsiella aerogenes")
mo_gbif("Klebsiella aerogenes")
mo_mycobank("Candida albicans")
mo_mycobank("Candida krusei")
mo_mycobank("Candida krusei", keep_synonyms = TRUE)


# abbreviations known in the field -----------------------------------------

mo_genus("MRSA")
mo_species("MRSA")
mo_shortname("VISA")
mo_gramstain("VISA")

mo_genus("EHEC")
mo_species("EIEC")
mo_name("UPEC")


# known subspecies ---------------------------------------------------------

mo_fullname("K. pneu rh")
mo_shortname("K. pneu rh")

# \donttest{
# Becker classification, see ?as.mo ----------------------------------------

mo_fullname("Staph epidermidis")
mo_fullname("Staph epidermidis", Becker = TRUE)

mo_shortname("Staph epidermidis")
mo_shortname("Staph epidermidis", Becker = TRUE)


# Lancefield classification, see ?as.mo ------------------------------------

mo_fullname("Strep agalactiae")
mo_fullname("Strep agalactiae", Lancefield = TRUE)

mo_shortname("Strep agalactiae")
mo_shortname("Strep agalactiae", Lancefield = TRUE)


# language support  --------------------------------------------------------

mo_gramstain("Klebsiella pneumoniae", language = "de") # German
mo_gramstain("Klebsiella pneumoniae", language = "nl") # Dutch
mo_gramstain("Klebsiella pneumoniae", language = "es") # Spanish
mo_gramstain("Klebsiella pneumoniae", language = "el") # Greek
mo_gramstain("Klebsiella pneumoniae", language = "uk") # Ukrainian

# mo_type is equal to mo_domain, but mo_domain will remain untranslated
mo_domain("Klebsiella pneumoniae")
mo_type("Klebsiella pneumoniae")
mo_domain("Klebsiella pneumoniae", language = "zh") # Chinese, no effect
mo_type("Klebsiella pneumoniae", language = "zh") # Chinese, translated

mo_fullname("S. pyogenes", Lancefield = TRUE, language = "de")
mo_fullname("S. pyogenes", Lancefield = TRUE, language = "uk")


# other --------------------------------------------------------------------

# gram stains and intrinsic resistance can be used as a filter in dplyr verbs
if (require("dplyr")) {
  example_isolates %>%
    filter(mo_is_gram_positive()) %>%
    count(mo_genus(), sort = TRUE)
}
if (require("dplyr")) {
  example_isolates %>%
    filter(mo_is_intrinsic_resistant(ab = "vanco")) %>%
    count(mo_genus(), sort = TRUE)
}

# get a list with the complete taxonomy (from kingdom to subspecies)
mo_taxonomy("Klebsiella pneumoniae")

# get a list with the taxonomy, the authors, Gram-stain,
# SNOMED codes, and URL to the online database
mo_info("Klebsiella pneumoniae")
# }
```
