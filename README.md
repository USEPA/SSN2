<!-- badges: start -->
[![CRAN](http://www.r-pkg.org/badges/version/SSN2)](https://cran.r-project.org/package=SSN2)
[![cran checks](https://badges.cranchecks.info/worst/SSN2.svg)](https://cran.r-project.org/web/checks/check_results_SSN2.html)
[![R-CMD-check](https://github.com/USEPA/SSN2/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/USEPA/SSN2/actions/workflows/R-CMD-check.yaml)
[![Project Status: Active – The project has reached a stable, usable state and is being actively developed.](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)
[![status](https://joss.theoj.org/papers/10.21105/joss.06389/status.svg)](https://joss.theoj.org/papers/10.21105/joss.06389)
<!-- badges: end -->

# SSN2: Spatial Modeling on Stream Networks

`SSN2` is an R package for spatial statistical modeling and prediction on
stream networks, including models based on in-stream distance.
Models are created using moving average constructions. Spatial linear models,
including explanatory variables, can be fit with (restricted) maximum likelihood.
Mapping and other graphical functions are included. It is the successor to the `SSN` R package. See the `SSN2` website for more: [https://usepa.github.io/SSN2/](https://usepa.github.io/SSN2/).

## Citation

If you use `SSN2` in a formal publication or report, please cite it. Citing `SSN2` lets us devote more resources to it in the future. View the `SSN2` citation by running
```r
citation(package = "SSN2")
```

```
#> 
#> To cite SSN2 in publications use:
#> 
#>   Dumelle M, Peterson EE, Ver Hoef JM, Pearse A, Isaak DJ (2024). SSN2:
#>   The next generation of spatial stream network modeling in R. Journal
#>   of Open Source Software, 9(99), 6389,
#>   https://doi.org/10.21105/joss.06389
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Article{,
#>     title = {{SSN2}: The next generation of spatial stream network modeling in {R}},
#>     author = {Michael Dumelle and Erin E. Peterson and Jay M. {Ver Hoef} and Alan Pearse and Daniel J. Isaak},
#>     journal = {Journal of Open Source Software},
#>     year = {2024},
#>     volume = {9},
#>     number = {99},
#>     pages = {6389},
#>     doi = {10.21105/joss.06389},
#>     url = {https://doi.org/10.21105/joss.06389},
#>     publisher = {The Open Journal},
#>   }
```

## Statement of Need

Streams provide vital aquatic services that sustain wildlife, provide drinking and irrigation water, and support recreational and cultural activities.  Data are often collected at various locations on a stream network and used to characterize spatial patterns in stream phenomena. For example, a manager may need to know how the amount of a hazardous chemical changes throughout a stream network to inform mitigation efforts. Comprehensive formulations of spatial stream network (SSN) models are provided by references in [this article](https://doi.org/10.21105/joss.06389). The `SSN2` **R** package is designed to help users fit SSN models to their stream network data.

SSN models use a spatial statistical modeling framework to describe unique and complex dependencies on a stream network resulting from a branching network structure, directional water flow, and differences in flow volume. These SSN models relate a continuous or discrete response variable to one or more explanatory variables, a spatially independent random error term, and up to three spatially dependent random error terms: tail-up random errors, tail-down random errors, and Euclidean random errors. Tail-up random errors restrict spatial dependence to flow-connected sites (i.e., water flows from an upstream to a downstream site) and incorporate spatial weights through an additive function to describe the branching network between sites. Tail-down random errors describe spatial dependence between both flow-connected and flow-unconnected sites (i.e., sites that share a common downstream junction but not flow), but spatial weights are not required. Euclidean random errors describe spatial dependence between sites based on straight-line distance and are governed by factors not confined to the stream network, such as regional geology. The variances and the length-scales of spatial dependence in the tail-up, tail-down, and Euclidean random errors are controlled by separate variance (i.e., partial sill) and range parameters, respectively, while the spatially independent variance (i.e., nugget) is controlled by another separate variance parameter. Here we briefly show how to use the `SSN2` **R** package to fit SSN models, inspect SSN models, and use SSN models to make predictions at unobserved locations on a stream network. To learn more, visit [our website](https://usepa.github.io/SSN2/). 


## Installation Instructions

Install and load the most recent approved version from CRAN by running
```r
# install the most recent approved version from CRAN
install.packages("SSN2")
# load the most recent approved version from CRAN
library(SSN2)
```

Install and load the most recent version of `SSN2` from GitHub by running
```r
# Installing from GitHub requires you first install the remotes package
install.packages("remotes")

# install the most recent version from GitHub
remotes::install_github("USEPA/SSN2", ref = "main")
# load the most recent development version from GitHub
library(SSN2)
```

Install and load the most recent development version of `SSN2` from GitHub by running
```r
# Installing from GitHub requires you first install the remotes package
install.packages("remotes")

# install the most recent version from GitHub
remotes::install_github("USEPA/SSN2", ref = "develop")
# load the most recent development version from GitHub
library(SSN2)
```

## Contributing to `SSN2`

We encourage users to report bugs and/or contribute to `SSN2`. For more detail on how to do this, please see our contributing guide (`CONTRIBUTING.md`).

## Getting Help

There are several ways to get help with `SSN2`:

1. Open a GitHub issue [link here](https://github.com/USEPA/SSN2/issues).
2. Email the SSN support team (support@spatialstreamnetworks.com or Dumelle.Michael@epa.gov)
3. Post on a support website like Stack Overflow or Cross Validated. 

## Example Usage

Below we provide a brief example showing how to use `SSN2`. For a thorough introduction to the software, see our introductory vignette [linked here](https://usepa.github.io/SSN2/articles/introduction.html). For a list of all functions available in `SSN2`, see our function reference [linked here](https://usepa.github.io/SSN2/reference/index.html).

We load `SSN2`, copy the `.ssn` object that comes with `SSN2` to the temporary directory, and create stream distance matrices used for modeling by running

```r
library(SSN2)
copy_lsn_to_temp()
path <- paste0(tempdir(), "/MiddleFork04.ssn")
mf04p <- ssn_import(path, predpts = "pred1km")
ssn_create_distmat(mf04p, predpts = "pred1km", overwrite = TRUE)
```

We fit and summarize an SSN model explaining summer mean stream temperature (`Summer_mn`) as a function of elevation (`ELEV_DEM`) and precipitation (`AREAWTMAP`) with exponential, spherical, and Gaussian structures for the tail-up, tail-down, and Euclidean errors, respectively, by running

```r
ssn_mod <- ssn_lm(
  formula = Summer_mn ~ ELEV_DEM + AREAWTMAP,
  ssn.object = mf04p,
  tailup_type = "exponential",
  taildown_type = "spherical",
  euclid_type = "gaussian",
  additive = "afvArea"
)
summary(ssn_mod)
```

```
#>
#> Call:
#> ssn_lm(formula = Summer_mn ~ ELEV_DEM + AREAWTMAP, ssn.object = mf04p,
#>     tailup_type = "exponential", taildown_type = "spherical",
#>     euclid_type = "gaussian", additive = "afvArea")
#>
#> Residuals:
#>     Min      1Q  Median      3Q     Max
#> -2.6956 -1.2231  0.2419  1.0316  1.5541
#>
#> Coefficients (fixed):
#>              Estimate Std. Error        df t value Pr(>|t|)
#> (Intercept) 75.881415  13.048405  0.784734   5.815  0.15513
#> ELEV_DEM    -0.027387   0.006056  9.142751  -4.522  0.00139 **
#> AREAWTMAP   -0.008665   0.003993 22.244165  -2.170  0.04094 *
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#>
#> Pseudo R-squared: 0.4054
#>
#> Coefficients (covariance):
#>               Effect     Parameter   Estimate
#>   tailup exponential  de (parsill)  1.250e+00
#>   tailup exponential         range  1.188e+05
#>   taildown spherical  de (parsill)  2.576e+00
#>   taildown spherical         range  3.374e+05
#>      euclid gaussian  de (parsill)  1.516e+01
#>      euclid gaussian         range  9.981e+04
#>               nugget        nugget  1.862e-02
#>
```

We tidy, glance at, and augment (with diagnostics) the fitted model by running

```r
tidy(ssn_mod, conf.int = TRUE)
```

```
#> # A tibble: 3 x 8
#>   term        estimate std.error     df statistic p.value  conf.low  conf.high
#>   <chr>          <dbl>     <dbl>  <dbl>     <dbl>   <dbl>     <dbl>      <dbl>
#> 1 (Intercept) 75.9      13.0      0.785      5.82 0.155   -248.     399.
#> 2 ELEV_DEM    -0.0274    0.00606  9.14      -4.52 0.00139   -0.0411  -0.0137
#> 3 AREAWTMAP   -0.00866   0.00399 22.2       -2.17 0.0409    -0.0169  -0.000390
```

```r
glance(ssn_mod)
```

```
#> # A tibble: 1 x 10
#>       n     p  npar value   AIC  AICc   BIC logLik deviance pseudo.r.squared
#>   <int> <dbl> <int> <dbl> <dbl> <dbl> <dbl>  <dbl>    <dbl>            <dbl>
#> 1    45     3     7  77.2  91.2  94.2  104.  -38.6     42.0            0.405
```

```r
head(augment(ssn_mod))
```

```
#> Simple feature collection with 6 features and 9 fields
#> Geometry type: POINT
#> Dimension:     XY
#> Bounding box:  xmin: -1528485 ymin: 927846.1 xmax: -1519790 ymax: 930808.7
#> Projected CRS: USA_Contiguous_Albers_Equal_Area_Conic
#> # A tibble: 6 x 10
#>   Summer_mn ELEV_DEM AREAWTMAP .fitted .resid   .hat    .cooksd .std.resid pid
#>       <dbl>    <int>     <dbl>   <dbl>  <dbl>  <dbl>      <dbl>      <dbl> <chr>
#> 1      14.9     1947     1001.    13.9  1.03  0.0499 0.00349        0.446  1
#> 2      14.7     1952     1001.    13.8  0.968 0.0368 0.00000153    -0.0110 2
#> 3      14.6     1958     1001.    13.6  1.02  0.0550 0.00131        0.260  3
#> 4      15.2     1923     1007.    14.5  0.725 0.125  0.0615         1.14   4
#> 5      14.5     1932     1007.    14.2  0.242 0.0225 0.0213        -1.67   5
#> 6      15.3     1940     1009.    14.0  1.29  0.0237 0.00412        0.713  6
#> # i 1 more variable: geometry <POINT [m]>
```

We make predictions at the prediction sites (`pred1km`) by running `predict()` (or `augment()`:

```r
preds <- predict(ssn_mod, newdata = "pred1km", interval = "prediction")
head(preds)
```

```
#>        fit      lwr      upr
#> 1 14.69521 14.34029 15.05013
#> 2 14.74433 14.31945 15.16921
#> 3 14.86453 14.48096 15.24810
#> 4 14.48970 12.79010 16.18929
#> 5 14.54476 12.89342 16.19610
#> 6 14.54338 14.11337 14.97340
```

## Imported Packages

`SSN2` imports the following **R** packages:

* generics: For exporting generic functions.
* graphics: For visualizations (e.g., `plot()`).
* Matrix: For efficient matrix manipulations.
* RSQLite: For various functions that read and write (e.g., `ssn_create_distmat()`).
* sf: For handling spatial data.
* spmodel: For various modeling functions (e.g., `randcov_initial()`) and generic functions (e.g., `loocv()`).
* stats: For various modeling functions (e.g., `confint()`).
* tibble: For creating tibbles as output for various functions (e.g., `tidy()`).
* utils: For various utility functions.
* withr: For path handling while reading and writing.

## Suggested Packages

`SSN2` suggests the following **R** packages:

* ggplot2: For vignette visualizations.
* knitr: For vignette building.
* rmarkdown: For vignette building.
* sp: For making `SSN` objects from the `SSN` **R** package compatible with `SSN2`.
* statmod: For modeling and simulation of inverse Gaussian data.
* testthat: For unit testing.

## License

This project is licensed under the GNU General Public License, [GPL-3](https://cran.r-project.org/web/licenses/GPL-3).

## EPA Disclaimer

The United States Environmental Protection Agency (EPA) GitHub project code is provided on an "as is" basis and the user assumes responsibility for its use. EPA has relinquished control of the information and no longer has responsibility to protect the integrity, confidentiality, or availability of the information. Any reference to specific commercial products, processes, or services by service mark, trademark, manufacturer, or otherwise, does not constitute or imply their endorsement, recommendation or favoring by EPA. The EPA seal and logo shall not be used in any manner to imply endorsement of any commercial product or activity by EPA or the United States Government.

