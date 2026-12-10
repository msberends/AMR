# Calculate the Mean AMR Distance

Calculates a normalised mean for antimicrobial resistance between
multiple observations, to help to identify similar isolates without
comparing antibiograms by hand.

## Usage

``` r
mean_amr_distance(x, ...)

# S3 method for class 'sir'
mean_amr_distance(x, ..., combine_SI = TRUE)

# S3 method for class 'data.frame'
mean_amr_distance(x, ..., combine_SI = TRUE)

amr_distance_from_row(amr_distance, row)
```

## Arguments

- x:

  A vector of class [sir](https://amr-for-r.org/reference/as.sir.md),
  [mic](https://amr-for-r.org/reference/as.mic.md) or
  [disk](https://amr-for-r.org/reference/as.disk.md), or a
  [data.frame](https://rdrr.io/r/base/data.frame.html) containing
  columns of any of these classes.

- ...:

  Variables to select. Supports [tidyselect
  language](https://tidyselect.r-lib.org/reference/starts_with.html)
  such as `where(is.mic)`, `starts_with(...)`, or `column1:column4`, and
  can thus also be [antimicrobial
  selectors](https://amr-for-r.org/reference/antimicrobial_selectors.md).

- combine_SI:

  A [logical](https://rdrr.io/r/base/logical.html) to indicate whether
  all values of S, SDD, and I must be merged into one, so the input only
  consists of S+I vs. R (susceptible vs. resistant) - the default is
  `TRUE`.

- amr_distance:

  The outcome of `mean_amr_distance()`.

- row:

  An index, such as a row number.

## Details

The mean AMR distance is effectively [the
Z-score](https://en.wikipedia.org/wiki/Standard_score); a normalised
numeric value to compare AMR test results which can help to identify
similar isolates, without comparing antibiograms by hand.

MIC values (see [`as.mic()`](https://amr-for-r.org/reference/as.mic.md))
are transformed with [`log2()`](https://rdrr.io/r/base/Log.html) first;
their distance is thus calculated as
`(log2(x) - mean(log2(x))) / sd(log2(x))`.

SIR values (see [`as.sir()`](https://amr-for-r.org/reference/as.sir.md))
are transformed using `"S"` = 1, `"I"` = 2, and `"R"` = 3. If
`combine_SI` is `TRUE` (default), the `"I"` will be considered to be 1.

For data sets, the mean AMR distance will be calculated per column,
after which the mean per row will be returned, see *Examples*.

Use `amr_distance_from_row()` to subtract distances from the distance of
one row, see *Examples*.

## Interpretation

Isolates with distances less than 0.01 difference from each other should
be considered similar. Differences lower than 0.025 should be considered
suspicious.

## Examples

``` r
sir <- random_sir(10)
sir
#> Class <sir>
#>  [1] I R I R R R I S R R
mean_amr_distance(sir)
#>  [1] -1.1618950  0.7745967 -1.1618950  0.7745967  0.7745967  0.7745967
#>  [7] -1.1618950 -1.1618950  0.7745967  0.7745967

mic <- random_mic(10)
mic
#> Class <mic>
#>  [1] 0.002    0.004    0.001    0.008    0.0005   0.008    16       0.125   
#>  [9] <=0.0002 1024    
mean_amr_distance(mic)
#>  [1] -0.5145958 -0.3739014 -0.6552902 -0.2332070 -0.7959846 -0.2332070
#>  [7]  1.3096176  0.3247567 -0.9819725  2.1537841
# equal to the Z-score of their log2:
(log2(mic) - mean(log2(mic))) / sd(log2(mic))
#>  [1] -0.5145958 -0.3739014 -0.6552902 -0.2332070 -0.7959846 -0.2332070
#>  [7]  1.3096176  0.3247567 -0.9819725  2.1537841

disk <- random_disk(10)
disk
#> Class <disk>
#>  [1] 50 30 36 33 20 27 31 19 27 32
mean_amr_distance(disk)
#>  [1]  2.23272685 -0.05724941  0.62974347  0.28624703 -1.20223754 -0.40074585
#>  [7]  0.05724941 -1.31673635 -0.40074585  0.17174822

y <- data.frame(
  id = LETTERS[1:10],
  amox = random_sir(10, ab = "amox", mo = "Escherichia coli"),
  cipr = random_disk(10, ab = "cipr", mo = "Escherichia coli"),
  gent = random_mic(10, ab = "gent", mo = "Escherichia coli"),
  tobr = random_mic(10, ab = "tobr", mo = "Escherichia coli")
)
y
#>    id amox cipr gent tobr
#> 1   A    R   31    8    2
#> 2   B    S   31    8 0.25
#> 3   C    R   31    8    1
#> 4   D    R   23    8 0.25
#> 5   E    S   24    8 0.25
#> 6   F    I   32    8  0.5
#> 7   G    R   30   16 0.25
#> 8   H    S   28   16    2
#> 9   I    R   26    8  0.5
#> 10  J    R   30    8 0.25
mean_amr_distance(y)
#> ℹ Calculating mean AMR distance based on columns "amox", "cipr", "gent", and
#>   "tobr"
#>  [1]  0.66321195 -0.42224876  0.46276602 -0.56231363 -0.96841307 -0.14377936
#>  [7]  0.57677775  0.53794568 -0.12779727 -0.01614931
y$amr_distance <- mean_amr_distance(y, is.mic(y))
#> ℹ Calculating mean AMR distance based on columns "gent" and "tobr"
y[order(y$amr_distance), ]
#>    id amox cipr gent tobr amr_distance
#> 2   B    S   31    8 0.25   -0.6380627
#> 4   D    R   23    8 0.25   -0.6380627
#> 5   E    S   24    8 0.25   -0.6380627
#> 10  J    R   30    8 0.25   -0.6380627
#> 6   F    I   32    8  0.5   -0.2371708
#> 9   I    R   26    8  0.5   -0.2371708
#> 3   C    R   31    8    1    0.1637210
#> 7   G    R   30   16 0.25    0.5477914
#> 1   A    R   31    8    2    0.5646129
#> 8   H    S   28   16    2    1.7504670

if (require("dplyr")) {
  y %>%
    mutate(
      amr_distance = mean_amr_distance(y),
      check_id_C = amr_distance_from_row(amr_distance, id == "C")
    ) %>%
    arrange(check_id_C)
}
#> ℹ Calculating mean AMR distance based on columns "amox", "cipr", "gent", and
#>   "tobr"
#>    id amox cipr gent tobr amr_distance check_id_C
#> 1   C    R   31    8    1   0.46276602 0.00000000
#> 2   H    S   28   16    2   0.53794568 0.07517966
#> 3   G    R   30   16 0.25   0.57677775 0.11401173
#> 4   A    R   31    8    2   0.66321195 0.20044593
#> 5   J    R   30    8 0.25  -0.01614931 0.47891534
#> 6   I    R   26    8  0.5  -0.12779727 0.59056330
#> 7   F    I   32    8  0.5  -0.14377936 0.60654538
#> 8   B    S   31    8 0.25  -0.42224876 0.88501478
#> 9   D    R   23    8 0.25  -0.56231363 1.02507965
#> 10  E    S   24    8 0.25  -0.96841307 1.43117909
if (require("dplyr")) {
  # support for groups
  example_isolates %>%
    filter(mo_genus() == "Enterococcus" & mo_species() != "") %>%
    select(mo, TCY, carbapenems()) %>%
    group_by(mo) %>%
    mutate(dist = mean_amr_distance(.)) %>%
    arrange(mo, dist)
}
#> ℹ Using column mo as input for `mo_genus()`
#> ℹ Using column mo as input for `mo_species()`
#> ℹ For `carbapenems()` using columns IPM (imipenem) and MEM (meropenem)
#> ℹ Calculating mean AMR distance based on columns "TCY", "IPM", and "MEM"
#> # A tibble: 63 × 5
#> # Groups:   mo [4]
#>    mo           TCY   IPM   MEM     dist
#>    <mo>         <sir> <sir> <sir>  <dbl>
#>  1 B_ENTRC_AVIM   S     S     NA   0    
#>  2 B_ENTRC_AVIM   S     S     NA   0    
#>  3 B_ENTRC_CSSL   NA    S     NA  NA    
#>  4 B_ENTRC_FACM   S     S     NA  -2.66 
#>  5 B_ENTRC_FACM   S     R     R   -0.423
#>  6 B_ENTRC_FACM   S     R     R   -0.423
#>  7 B_ENTRC_FACM   NA    R     R    0.224
#>  8 B_ENTRC_FACM   NA    R     R    0.224
#>  9 B_ENTRC_FACM   NA    R     R    0.224
#> 10 B_ENTRC_FACM   NA    R     R    0.224
#> # ℹ 53 more rows
```
