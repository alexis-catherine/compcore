# Compositional data

This article sets out the ideas behind compcore, and so behind compQG
and qtl2comp, with small calculations. No model is fitted: the genetic
and residual covariance matrices below are written down by hand, as if
they had come from a fit, so every chunk runs in well under a second.
For the functions themselves, start with
[`vignette("compcore")`](https://alexisgarretson.com/compcore/articles/compcore.md).

``` r

library(compcore)
```

## 1. Compositional traits

A trait is compositional when it is made of parts of a whole and only
the relative sizes of the parts carry information. Cell-type proportions
from a blood differential or from deconvolved expression, body
composition, milk components, microbiome relative abundances and time
budgets are all examples. Whether they arrive as proportions,
percentages or counts, the total is either fixed by design (100%, 24
hours) or uninformative (how many cells were counted, how deeply a
sample was sequenced).

Because the total is fixed, the parts cannot vary on their own. That
constraint, closure, is behind every problem below.

## 2. Correlations from closure

Take four parts whose absolute amounts vary independently, then express
each individual’s amounts as shares of its total, which is all a blood
smear or a sequencing run shows.

``` r

set.seed(1)
n <- 5000
amounts <- cbind(neut = rlnorm(n, log(50), 0.4),
                 lymph = rlnorm(n, log(30), 0.4),
                 mono = rlnorm(n, log(15), 0.4),
                 eos = rlnorm(n, log(5), 0.4))
props <- closure(amounts)

round(cor(amounts), 2)
#>        neut lymph mono   eos
#> neut   1.00 -0.01 0.03  0.00
#> lymph -0.01  1.00 0.00 -0.02
#> mono   0.03  0.00 1.00  0.01
#> eos    0.00 -0.02 0.01  1.00
round(cor(props), 2)
#>        neut lymph  mono   eos
#> neut   1.00 -0.80 -0.44 -0.27
#> lymph -0.80  1.00 -0.13 -0.01
#> mono  -0.44 -0.13  1.00  0.12
#> eos   -0.27 -0.01  0.12  1.00
```

The proportions are correlated, mostly negatively, although the amounts
are independent. Neutrophils make up half the total, so when they go up
every other share goes down. These correlations come from the arithmetic
of closure, not from biology, and the same happens to genetic
correlations between proportions (Section 6).

Correlations between proportions also depend on which other parts were
measured. Drop eosinophils and close the remaining three parts again:

``` r

sub <- closure(props[, c("neut", "lymph", "mono")])
round(c(four_parts = cor(props[, "lymph"], props[, "mono"]),
        three_parts = cor(sub[, "lymph"], sub[, "mono"])), 3)
#>  four_parts three_parts 
#>      -0.130      -0.115
```

The lymphocyte-monocyte correlation changed though nothing about those
two cell types did. A method whose answer about two parts depends on
which other parts were measured is subcompositionally incoherent, and
studies that measured different sets of parts cannot be compared on that
scale.

## 3. Log-ratios

The ratio of two parts does not depend on the total, so it is the same
in amounts, proportions, percentages or any subcomposition:

``` r

i <- 1:3
cbind(amounts = amounts[i, "lymph"] / amounts[i, "mono"],
      proportions = props[i, "lymph"] / props[i, "mono"],
      subcomposition = sub[i, "lymph"] / sub[i, "mono"])
#>       amounts proportions subcomposition
#> [1,] 1.504304    1.504304       1.504304
#> [2,] 3.925187    3.925187       3.925187
#> [3,] 1.546552    1.546552       1.546552
```

Logarithms of ratios can take any real value and behave well under
addition. Aitchison (1986) built a statistical theory of compositions on
them. A log-ratio such as `log(neut / lymph)` is an ordinary
quantitative trait, with a heritability and genetic correlations that
closure does not distort.

## 4. Coordinates: the ilr transform

With `D` parts there are many log-ratios, but only `D - 1` are free. A
multivariate model needs exactly `D - 1` traits that carry all the
information without redundancy. The isometric log-ratio (ilr) transform
(Egozcue et al. 2003) gives such a set. Each coordinate is a scaled
log-ratio of the geometric means of two groups of parts, and the
coordinates are orthonormal, so distances and variances behave as in
ordinary Euclidean space.

``` r

Z <- comp_ilr(props[1:3, ])
Z
#>            z1        z2        z3
#> [1,] 1.235381 0.6854914 0.6098395
#> [2,] 1.285008 1.4098933 0.5081915
#> [3,] 1.237233 0.7113096 0.6153877
#> attr(,"basis")
#>               z1         z2         z3
#> neut   0.8660254  0.0000000  0.0000000
#> lymph -0.2886751  0.8164966  0.0000000
#> mono  -0.2886751 -0.4082483  0.7071068
#> eos   -0.2886751 -0.4082483 -0.7071068
#> attr(,"basis")attr(,"contrasts")
#> [1] "neut / lymph+mono+eos" "lymph / mono+eos"      "mono / eos"
attr(attr(Z, "basis"), "contrasts")
#> [1] "neut / lymph+mono+eos" "lymph / mono+eos"      "mono / eos"
round(comp_ilr_inv(Z), 4)
#>        neut  lymph   mono    eos
#> [1,] 0.5502 0.2312 0.1537 0.0649
#> [2,] 0.5028 0.3605 0.0919 0.0448
#> [3,] 0.5491 0.2352 0.1521 0.0637
```

The `D x (D - 1)` matrix that defines the coordinates is the basis. Its
columns are orthonormal and each sums to zero. The default is the pivot
basis of Hron et al. (2012), in which coordinate `j` contrasts part `j`
with every part after it.

``` r

Psi <- comp_ilr_basis(4, parts = colnames(props))
round(crossprod(Psi), 10)
#>    z1 z2 z3
#> z1  1  0  0
#> z2  0  1  0
#> z3  0  0  1
colSums(Psi)
#>            z1            z2            z3 
#> -1.665335e-16 -1.110223e-16  1.110223e-16
```

Every other valid basis is a rotation of this one.
[`comp_sbp_basis()`](https://alexisgarretson.com/compcore/reference/comp_sbp_basis.md)
builds balances from a sequential binary partition, for coordinates with
a meaning of their own (see
[`vignette("compcore")`](https://alexisgarretson.com/compcore/articles/compcore.md)).

## 5. Results that do not depend on the basis

A model fitted to ilr coordinates gives `(D - 1) x (D - 1)` genetic and
residual covariance matrices, `VA` and `VR`. Their entries depend on the
basis: the heritability of `z1` in one basis is the heritability of a
different log-contrast from `z1` in another.

Any log-ratio can be written as a vector `w` of weights on the centred
log-ratio (clr) scale: +1 on `a` and -1 on `b` for `log(a / b)`. Its
genetic variance is `w' Psi VA Psi' w`. Rotating the basis by an
orthogonal `Q` turns `VA` into `Q' VA Q` and `Psi` into `Psi Q`, so
`Psi VA Psi'`, and every log-ratio heritability, is unchanged.

``` r

VA <- matrix(c(0.30, 0.10, 0.05,
               0.10, 0.20, 0.02,
               0.05, 0.02, 0.15), 3)
VR <- diag(c(0.4, 0.3, 0.5))

Q <- qr.Q(qr(matrix(rnorm(9), 3)))
Psi2 <- comp_ilr_basis(4, rotation = Q, parts = colnames(props))
VA2 <- t(Q) %*% VA %*% Q
VR2 <- t(Q) %*% VR %*% Q

W <- parse_logratios(c("neut/lymph", "mono/eos", "neut+lymph/mono+eos"),
                     colnames(props))
round(rbind(pivot = logratio_summaries(VA, VA + VR, Psi, W),
            rotated = logratio_summaries(VA2, VA2 + VR2, Psi2, W)), 3)
#>         h2_logratio[neut/lymph] h2_logratio[mono/eos]
#> pivot                      0.32                 0.231
#> rotated                    0.32                 0.231
#>         h2_logratio[neut+lymph/mono+eos] rG_logratio[neut/lymph ~ mono/eos]
#> pivot                              0.496                              0.182
#> rotated                            0.496                              0.182
#>         rG_logratio[neut/lymph ~ neut+lymph/mono+eos]
#> pivot                                           0.339
#> rotated                                         0.339
#>         rG_logratio[mono/eos ~ neut+lymph/mono+eos]
#> pivot                                         0.204
#> rotated                                       0.204
```

The heritabilities of the coordinates themselves do change:

``` r

round(rbind(pivot = diag(VA) / diag(VA + VR),
            rotated = diag(VA2) / diag(VA2 + VR2)), 3)
#>          [,1]  [,2]  [,3]
#> pivot   0.429 0.400 0.231
#> rotated 0.246 0.347 0.455
```

The variation matrix holds the variance of every pairwise log-ratio, so
the ratio of its genetic and phenotypic versions gives every pairwise
log-ratio heritability at once:

``` r

round(variation_matrix(VA, Psi) / variation_matrix(VA + VR, Psi), 3)
#>        neut lymph  mono   eos
#> neut    NaN 0.320 0.379 0.455
#> lymph 0.320   NaN 0.327 0.369
#> mono  0.379 0.327   NaN 0.231
#> eos   0.455 0.369 0.231   NaN
```

Three summaries describe the whole composition at once, and none of them
depends on the basis either:

- `h2_trace`, the trace heritability, is `tr(VA) / tr(VA + VR)`. The
  trace of an ilr-scale covariance matrix is the sum of the clr
  variances, the total variance of the composition, so `h2_trace` is the
  share of that total that is genetic. It is a single number for the
  whole composition, not the heritability of any one log-ratio.
- `h2_min` and `h2_max` are the lowest and highest heritability of any
  log-contrast, the eigenvalues of `(VA + VR)^-1 VA`. `h2_trace` always
  lies between them.
- g_max is the leading eigenvector of `VA`, written as clr loadings: the
  direction in which the composition has most genetic variance.
  `gmax_share` is its share of `tr(VA)`.

[`comp_vc_summary()`](https://alexisgarretson.com/compcore/reference/comp_vc_summary.md)
returns all of them, with the pairwise log-ratio summaries:

``` r

s <- comp_vc_summary(VA, VR, Psi)
round(s[c("h2_trace", "h2_min", "h2_max", "gmax_share")], 3)
#>   h2_trace     h2_min     h2_max gmax_share 
#>      0.351      0.214      0.505      0.576
round(s[grep("^gmax\\[", names(s))], 3)
#>  gmax[neut] gmax[lymph]  gmax[mono]   gmax[eos] 
#>       0.721       0.171      -0.283      -0.609
```

Report log-ratio heritabilities, genetic correlations between
log-ratios, and proportion-scale summaries, all of which are basis-free.
Report coordinate heritabilities only for a basis chosen for its
meaning.

## 6. Two scales: log-ratios and proportions

Log-ratios are the natural scale for a model, but many questions are
about the proportions themselves, such as the heritability of the
neutrophil percentage.
[`comp_to_proportion()`](https://alexisgarretson.com/compcore/reference/comp_to_proportion.md)
pushes the ilr-scale genetic and residual distributions through the
inverse transform. The default `"exact"` method integrates over the
phenotypic distribution by Monte Carlo; `"delta"` uses the Jacobian at
the centre only.

``` r

mu <- as.numeric(comp_ilr(rbind(c(0.5, 0.3, 0.15, 0.05)), Psi))
ps <- comp_to_proportion(mu, VA, VR, Psi, n_mc = 2e4, seed = 1)
round(ps$h2, 3)
#>  neut lymph  mono   eos 
#> 0.362 0.277 0.298 0.308
```

The two scales can give quite different answers, especially for rare
parts. A part that is 5% of the whole can barely move in absolute terms,
so its proportion can have low heritability while the log-ratios
involving it are clearly heritable. Neither answer is wrong; they
describe different traits. Say which scale each result is on.

The delta method can be far off for rare parts, which is why `"exact"`
is the default. With a part at 0.5% and three times the variance:

``` r

mu_rare <- as.numeric(comp_ilr(rbind(c(0.5, 0.3, 0.195, 0.005)), Psi))
round(rbind(
  exact = comp_to_proportion(mu_rare, 3 * VA, 3 * VR, Psi, n_mc = 2e4,
                             seed = 1)$h2,
  delta = comp_to_proportion(mu_rare, 3 * VA, 3 * VR, Psi,
                             method = "delta")$h2), 3)
#>        neut lymph  mono   eos
#> exact 0.326 0.255 0.297 0.139
#> delta 0.354 0.302 0.372 0.409
```

### Genetic correlations and closure

Genetic correlations between proportions describe how two percentages,
as measured, move together genetically. Part of each is forced by
closure: the rows of a proportion-scale covariance matrix sum to zero,
so the genetic covariances of one part with all the others add to minus
its own genetic variance.

``` r

round(ps$rG, 2)
#>        neut lymph  mono   eos
#> neut   1.00 -0.66 -0.63 -0.62
#> lymph -0.66  1.00 -0.10  0.09
#> mono  -0.63 -0.10  1.00  0.47
#> eos   -0.62  0.09  0.47  1.00
round(rowSums(ps$VA), 12)
#>  neut lymph  mono   eos 
#>     0     0     0     0
```

A genetic correlation between two single parts that is free of closure
cannot be estimated, because proportions carry no information about
absolute amounts. What can be estimated is the genetic correlation
between log-ratios, such as each part against a common reference, or
between balances of a partition chosen in advance. Report those as the
main result:

``` r

W_ref <- parse_logratios(c("neut/lymph", "mono/lymph", "eos/lymph"),
                         colnames(props))
round(logratio_summaries(VA, VA + VR, Psi, W_ref), 3)
#>              h2_logratio[neut/lymph]              h2_logratio[mono/lymph] 
#>                                0.320                                0.327 
#>               h2_logratio[eos/lymph] rG_logratio[neut/lymph ~ mono/lymph] 
#>                                0.369                                0.256 
#>  rG_logratio[neut/lymph ~ eos/lymph]  rG_logratio[mono/lymph ~ eos/lymph] 
#>                                0.078                                0.603
```

## 7. Zeros

A zero has no logarithm, so a composition with a zero part has no
log-ratio coordinates. Zeros are common for rare parts in count data: a
200-cell differential may not include an eosinophil.
[`comp_ilr()`](https://alexisgarretson.com/compcore/reference/comp_ilr.md)
stops at zeros and says where they are, and
[`comp_replace_zeros()`](https://alexisgarretson.com/compcore/reference/comp_replace_zeros.md)
offers two ways to replace them:

``` r

Y <- closure(rbind(c(neut = 120, lymph = 75, mono = 5, eos = 0),
                   c(neut = 90, lymph = 95, mono = 12, eos = 3)))
comp_replace_zeros(Y, delta = 1e-3)
#> Replacing 1 zeros in 1 rows (eos: 1).
#>        neut    lymph     mono   eos
#> [1,] 0.5994 0.374625 0.024975 0.001
#> [2,] 0.4500 0.475000 0.060000 0.015
comp_replace_zeros(Y, method = "squeeze")
#> Replacing 1 zeros in 1 rows (eos: 1).
#>       neut  lymph   mono    eos
#> [1,] 0.425 0.3125 0.1375 0.1250
#> [2,] 0.350 0.3625 0.1550 0.1325
```

The multiplicative method (Martin-Fernández et al. 2003) puts `delta` in
place of each zero and shrinks the other parts of that row, leaving
their ratios unchanged. It works one row at a time, so it gives the same
answer whether the data are subset before or after. The squeeze
(Smithson and Verkuilen 2006) moves every row slightly toward the equal
composition; it needs no tuning value but changes all ratios a little,
and by an amount that depends on the number of rows, so apply it once to
the full data set before any subsetting.

Either choice affects log-ratios that involve the replaced part, and
`delta` sets how extreme those log-ratios are. A replaced zero is an
outlier on the log scale, and a smaller `delta` adds residual variance
to every log-ratio with that part, which lowers heritability estimates.
For counts, take `delta` near 0.65 divided by a typical row total (about
0.003 for a 200-cell differential), which places zeros just below one
observed count. The squeeze places zeros at `1 / (D N)` for `N` rows
whatever the counts, so in a large data set it behaves like a very small
`delta`.

To see the size of the effect, take a composition whose rarest part
averages about 1%, count 200 cells from each of 2,000 individuals, and
compare the variance of `log(eos / lymph)` after replacement with its
variance in the true proportions:

``` r

set.seed(2)
true_props <- closure(cbind(amounts[1:2000, 1:3],
                            eos = rlnorm(2000, log(1), 0.6)))
counts <- t(apply(true_props, 1, function(p) rmultinom(1, 200, p)))
colnames(counts) <- colnames(true_props)
mean(counts[, "eos"] == 0)
#> [1] 0.1675

logratio_var <- function(Y) var(log(Y[, "eos"] / Y[, "lymph"]))
deltas <- c(1e-5, 1e-4, 1e-3, 0.65 / 200, 0.01)
replaced <- numeric(length(deltas))
for (j in seq_along(deltas)) {
  Yj <- suppressMessages(comp_replace_zeros(closure(counts),
                                            delta = deltas[j]))
  replaced[j] <- logratio_var(Yj)
}
squeezed <- suppressMessages(comp_replace_zeros(closure(counts),
                                                method = "squeeze"))
round(c(true = logratio_var(true_props),
        setNames(replaced, paste0("delta = ", signif(deltas, 2))),
        squeeze = logratio_var(squeezed)), 2)
#>           true  delta = 1e-05  delta = 1e-04  delta = 0.001 delta = 0.0032 
#>           0.54           7.57           3.74           1.40           0.77 
#>   delta = 0.01        squeeze 
#>           0.54           3.46
```

About one individual in six has no eosinophil in the count. With
`delta = 1e-5` the variance of the log-ratio is fourteen times its true
value, and the squeeze, which here puts zeros at `1 / (4 x 2000)`, is
not much better. The rule of thumb removes most of the inflation. The
value that does best depends on the counts and on how rare the part is,
which is why it is worth repeating an analysis over a few values of
`delta`.

Zeros in estimated proportions, such as those from cell-type
deconvolution, reflect estimation error rather than a missing count, so
the rule of thumb does not carry over. There, and whenever many records
have zeros in the same part, check that conclusions hold over a grid of
`delta` values, or merge that part with a related one.

Deconvolution adds a second problem: near-zeros. Methods such as
BayesPrism rarely return an exact zero; a cell type they find absent
gets a value such as `1e-6`. Literal replacement changes nothing there,
since nothing is exactly zero, and those values become log-ratios far
out in the tail. `below_delta = TRUE` treats every value below `delta`
as a zero, so `delta` acts as a detection limit:

``` r

Yd <- rbind(c(cm = 0.62, fib = 0.30, endo = 0.0799990, imm = 1e-6),
            c(cm = 0.55, fib = 0.33, endo = 0.0900000, imm = 0.03))
comp_replace_zeros(Yd, delta = 1e-3)                      # unchanged
#>        cm  fib     endo   imm
#> [1,] 0.62 0.30 0.079999 1e-06
#> [2,] 0.55 0.33 0.090000 3e-02
comp_replace_zeros(Yd, delta = 1e-3, below_delta = TRUE)  # 1e-6 -> 1e-3
#> Replacing 1 values below `delta` in 1 rows (imm: 1).
#>             cm       fib       endo   imm
#> [1,] 0.6193806 0.2997003 0.07991908 0.001
#> [2,] 0.5500000 0.3300000 0.09000000 0.030
```

The choice can matter far more than the choice between exact-zero
methods: in deconvolved mouse liver proportions it moved one QTL peak
from `-log10 p` near 4 to above 7 while leaving the other loci where
they were. When the proportions come from deconvolution, run the
analysis with and without `below_delta`, and over a few values of
`delta`, and report which results hold under all of them.

## 8. Summary

Include every part, including any remainder such as water in milk or
“other” cell types, because leaving one out changes the closure and so
every proportion-scale result. Do not analyse proportions one at a time
and compare the results, since closure ties them together. Say which
scale each result is on, prefer basis-free summaries unless the basis
was chosen on purpose, and check that results hold under other ways of
replacing zeros.

## References

- Aitchison J (1986). *The Statistical Analysis of Compositional Data*.
  Chapman and Hall.
- Egozcue JJ, Pawlowsky-Glahn V, Mateu-Figueras G, Barceló-Vidal C
  (2003). Isometric logratio transformations for compositional data
  analysis. *Mathematical Geology* 35:279-300.
  [doi:10.1023/A:1023818214614](https://doi.org/10.1023/A:1023818214614)
- Hron K, Filzmoser P, Thompson K (2012). Linear regression with
  compositional explanatory variables. *Journal of Applied Statistics*
  39:1115-1128.
  [doi:10.1080/02664763.2011.644268](https://doi.org/10.1080/02664763.2011.644268)
- Martín-Fernández JA, Barceló-Vidal C, Pawlowsky-Glahn V (2003).
  Dealing with zeros and missing values in compositional data sets using
  nonparametric imputation. *Mathematical Geology* 35:253-278.
  [doi:10.1023/A:1023866030544](https://doi.org/10.1023/A:1023866030544)
- Pawlowsky-Glahn V, Egozcue JJ, Tolosana-Delgado R (2015). *Modeling
  and Analysis of Compositional Data*. Wiley.
- Smithson M, Verkuilen J (2006). A better lemon squeezer?
  Maximum-likelihood regression with beta-distributed dependent
  variables. *Psychological Methods* 11:54-71.
  [doi:10.1037/1082-989X.11.1.54](https://doi.org/10.1037/1082-989X.11.1.54)
