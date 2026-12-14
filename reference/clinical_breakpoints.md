# Data Set with Clinical Breakpoints for SIR Interpretation

Data set containing clinical breakpoints to interpret MIC and disk
diffusion to SIR values, according to international guidelines. This
data set contains breakpoints for humans, 7 different animal groups, and
ECOFFs.

These breakpoints are currently implemented:

- For **clinical microbiology**: EUCAST 2011-2026 and CLSI 2011-2026;

- For **veterinary microbiology**: EUCAST 2021-2026 and CLSI 2019-2026;

- For **ECOFFs** (Epidemiological Cut-off Values): EUCAST 2020-2026 and
  CLSI 2022-2026.

Use [`as.sir()`](https://amr-for-r.org/reference/as.sir.md) to transform
MICs or disks measurements to SIR values.

## Usage

``` r
clinical_breakpoints
```

## Format

A [tibble](https://tibble.tidyverse.org/reference/tibble.html) with 50
664 observations and 15 variables:

- `guideline`  
  Name of the guideline

- `type`  
  Breakpoint type, either `"ECOFF"`, `"animal"`, or `"human"`

- `host`  
  Host of infectious agent. This is mostly useful for veterinary
  breakpoints and is either `"ECOFF"`, `"aquatic"`, `"cats"`,
  `"cattle"`, `"dogs"`, `"horse"`, `"human"`, `"poultry"`, or `"swine"`

- `method`  
  Testing method, either `"DISK"` or `"MIC"`

- `site`  
  Body site for which the breakpoint must be applied, e.g. "Oral" or
  "Respiratory". Screening tests have the site "Screen". EUCAST's values
  for topical use have the site "Topical" and are cut-off values instead
  of clinical breakpoints, except for mupirocin in nasal decolonisation;
  screening tests for topical use have "Topical, Screen". See *Topical
  Use* in [`as.sir()`](https://amr-for-r.org/reference/as.sir.md)

- `mo`  
  Microbial ID, see
  [`as.mo()`](https://amr-for-r.org/reference/as.mo.md)

- `rank_index`  
  Taxonomic rank index of `mo`, used to choose the most specific
  breakpoint (the lowest index): 1 for subspecies and infraspecies, 2
  for species, 2.5 for species groups (e.g., *Streptococcus* group A), 3
  for genus, 4 for family, 5 for order, 5.5 for anaerobic bacteria, 6
  for other groups (e.g., Gram-negative bacteria), and 7 for non-species
  related (PK-PD) breakpoints. Blocking rows (see *Details*) have the
  rank index of their organism + 0.1, e.g., 2.6 for a species group, so
  that a breakpoint for the same organism always takes precedence.

- `ab`  
  Antimicrobial code as used by this package, EARS-Net and WHONET, see
  [`as.ab()`](https://amr-for-r.org/reference/as.ab.md)

- `ref_tbl`  
  Info about where the guideline rule can be found

- `disk_dose`  
  Dose of the used disk diffusion method

- `breakpoint_S`  
  Lowest MIC value or highest number of millimetres that leads to "S",
  is `NA` for blocking rows (see *Details*). EUCAST MIC breakpoints are
  stored as the common MIC values of the dilutions that EUCAST means,
  e.g., 0.064 for 0.06 mg/L, and EUCAST's off-scale breakpoint of 0.001
  mg/L as the lowest MIC level of this package (see *Details*).

- `breakpoint_R`  
  Highest MIC value or lowest number of millimetres that leads to "R",
  can be `NA`

- `uti`  
  A [logical](https://rdrr.io/r/base/logical.html) value
  (`TRUE`/`FALSE`) to indicate whether the rule applies to a urinary
  tract infection (UTI)

- `is_SDD`  
  A [logical](https://rdrr.io/r/base/logical.html) value
  (`TRUE`/`FALSE`) to indicate whether the intermediate range between
  "S" and "R" should be interpreted as "SDD", instead of "I". This
  currently applies to 72 breakpoints.

- `note`  
  Notes from the guideline that apply to the breakpoint, if available

## Details

### Different Types of Breakpoints

Supported types of breakpoints are ECOFF, animal, and human. ECOFF
(Epidemiological cut-off) values are used in antimicrobial
susceptibility testing to differentiate between wild-type and
non-wild-type strains of bacteria or fungi.

The default is `"human"`, which can also be set with the package option
[`AMR_breakpoint_type`](https://amr-for-r.org/reference/AMR-options.md).
Use
[`as.sir(..., breakpoint_type = ...)`](https://amr-for-r.org/reference/as.sir.md)
to interpret raw data using a specific breakpoint type, e.g.
`as.sir(..., breakpoint_type = "ECOFF")` to use ECOFFs.

### Blocking Rows

Where EUCAST lists an organism but gives no breakpoint for it (e.g.
"IE", "-", "Note", an organism excluded with "except", or no S category
for a zone diameter),
[`as.sir()`](https://amr-for-r.org/reference/as.sir.md) must not fall
back to the breakpoint of a broader taxon, such as the breakpoint for
*Vibrio* spp. where EUCAST gives "IE" for *V. fluvialis*. Such cases are
included as "blocking rows": rows in which `breakpoint_S` and
`breakpoint_R` are both `NA` and the `note` starts with
`"[No breakpoint]"` followed by the reason.
[`as.sir()`](https://amr-for-r.org/reference/as.sir.md) returns `NA` for
these. Blocking rows are also included for the order Enterobacterales in
CLSI 2011-2019, of which the breakpoints are missing from the source
(WHONET AMRIE), except for cefazolin;
[`as.sir()`](https://amr-for-r.org/reference/as.sir.md) returns `NA`
with a warning for these (see
[\#335](https://github.com/msberends/AMR/issues/335)). This currently
applies to 4 280 rows. Remove them with
`subset(clinical_breakpoints, !is.na(breakpoint_S))` if only actual
breakpoints are needed.

**EUCAST's breakpoints in brackets** are not in this data set. EUCAST
bases these on ECOFFs, and states that reporting S or I should be
avoided. [`as.sir()`](https://amr-for-r.org/reference/as.sir.md)
therefore treats them as absent, and can use PK/PD breakpoints or, for
unknown UTI status, UTI breakpoints instead. All bracketed values are
kept in the [raw import of the EUCAST
tables](https://github.com/msberends/AMR/blob/main/data-raw/breakpoints_eucast_raw.csv)
(column `is_bracketed`).

### EUCAST MIC Notation

EUCAST shortens the twofold MIC dilutions below 0.25 mg/L in its tables,
e.g., 0.06 mg/L for the dilution 0.0625 mg/L, as explained in the Notes
of the EUCAST Clinical Breakpoint Tables. A breakpoint printed as 0.06
mg/L is thus higher than 0.06 mg/L. This data set holds each dilution
that EUCAST means as its common MIC value, i.e., 0.125, 0.064, 0.032,
0.016, 0.008, 0.004 and 0.002 mg/L. The exact dilutions, e.g., 0.0625
mg/L, are also valid MIC values (see
[`as.mic()`](https://amr-for-r.org/reference/as.mic.md)), but the common
value is at least as high as every notation of its dilution, e.g., 0.06,
0.0625 and 0.064 mg/L, so that
[`as.sir()`](https://amr-for-r.org/reference/as.sir.md) can compare MICs
literally, whichever notation a laboratory reports. Of EUCAST's
notations, only 0.06 and 0.03 mg/L are therefore stored differently, as
0.064 and 0.032 mg/L. The `note` of these rows starts with or contains
`"[MIC notation]"`. EUCAST's off-scale breakpoint S \<= 0.001 mg/L,
which categorises wild-type isolates as "Susceptible, increased
exposure" (I), is stored as the lowest MIC level of this package, 0.0001
mg/L, with the note `"[Off-scale breakpoint]"`. The values as printed by
EUCAST are kept in the [raw import of the EUCAST
tables](https://github.com/msberends/AMR/blob/main/data-raw/breakpoints_eucast_raw.csv).

Where another guideline has no S category for a zone diameter, such as
CLSI for fluconazole in *C. glabrata* (SDD and R only), only
`breakpoint_R` is given, and the `note` starts with `"[No S category]"`.
[`as.sir()`](https://amr-for-r.org/reference/as.sir.md) then returns R
where applicable, and `NA` otherwise.

### Imported From WHONET

Some breakpoints in this package were validated through and imported
from [WHONET](https://whonet.org), a free desktop Windows application
developed and supported by the WHO Collaborating Centre for Surveillance
of Antimicrobial Resistance. More can be read on [their
website](https://whonet.org). The developers of WHONET and this `AMR`
package have been in contact about sharing their work. We highly
appreciate their great development on the WHONET software.

From WHONET, imported were:

- All CLSI breakpoints, including ECOFF

- All non-human EUCAST breakpoints, including ECOFF

- Human EUCAST breakpoints between 2011 and 2018, except the antifungal
  breakpoints of 2018

Human EUCAST breakpoints from 2019 onwards (antifungal breakpoints from
2018 onwards, from the EUCAST antifungal breakpoint tables v9.0 onwards)
were retrieved directly from the EUCAST Clinical Breakpoint Tables
published on <https://www.eucast.org>, using [this
script](https://github.com/msberends/AMR/blob/main/data-raw/_reproduction_scripts/reproduction_of_clinical_breakpoints_eucast.R).

Our WHONET import script can be [found
here](https://github.com/msberends/AMR/blob/main/data-raw/_reproduction_scripts/reproduction_of_clinical_breakpoints.R).

### Response From CLSI and EUCAST

The CEO of CLSI and the chairman of EUCAST have endorsed the work and
public use of this `AMR` package (and consequently the use of their
breakpoints) in June 2023, when future development of distributing
clinical breakpoints was discussed in a meeting between CLSI, EUCAST,
WHO, developers of WHONET software, and developers of this `AMR`
package.

### Download Note

This `AMR` package (and the WHONET software as well) contains rather
complex internal methods to apply the guidelines. For example, some
breakpoints must be applied on certain species groups (which are in case
of this package available through the
[microorganisms.groups](https://amr-for-r.org/reference/microorganisms.groups.md)
data set). It is important that this is considered when implementing the
breakpoints for own use.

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

[intrinsic_resistant](https://amr-for-r.org/reference/intrinsic_resistant.md)

## Examples

``` r
clinical_breakpoints
#> # A tibble: 50,664 × 15
#>    guideline   type  host  method site    mo            rank_index ab   ref_tbl 
#>    <chr>       <chr> <chr> <chr>  <chr>   <mo>               <dbl> <ab> <chr>   
#>  1 EUCAST 2026 human human DISK   NA      B_ACHRMB_XYLS          2 MEM  A.xylos…
#>  2 EUCAST 2026 human human MIC    NA      B_ACHRMB_XYLS          2 MEM  A.xylos…
#>  3 EUCAST 2026 human human DISK   NA      B_ACHRMB_XYLS          2 SXT  A.xylos…
#>  4 EUCAST 2026 human human MIC    NA      B_ACHRMB_XYLS          2 SXT  A.xylos…
#>  5 EUCAST 2026 human human DISK   NA      B_ACHRMB_XYLS          2 TZP  A.xylos…
#>  6 EUCAST 2026 human human MIC    NA      B_ACHRMB_XYLS          2 TZP  A.xylos…
#>  7 EUCAST 2026 human human DISK   Infect… B_ACNTB                3 AMK  Acineto…
#>  8 EUCAST 2026 human human MIC    Infect… B_ACNTB                3 AMK  Acineto…
#>  9 EUCAST 2026 human human DISK   NA      B_ACNTB                3 CIP  Acineto…
#> 10 EUCAST 2026 human human DISK   Topical B_ACNTB                3 CIP  Topical…
#> # ℹ 50,654 more rows
#> # ℹ 6 more variables: disk_dose <chr>, breakpoint_S <dbl>, breakpoint_R <dbl>,
#> #   uti <lgl>, is_SDD <lgl>, note <chr>
```
