# Rcpp package for solveOLG_closed_earn_link_Rcpp
An Rcpp package containing routines to solve a simple AK-OLG-model with earnings-pension link (detrended by labor-augmenting productivity growth) for a closed economy

## About
This package is a prerequisite for running `solveOLG_closed_earn_link_Rcpp`. The package provides the same routines as in `solveOLG_closed_earn_link_R` rewritten in C++ using the linear algebra library Eigen (`RcppEigen`), based on the slim fixed-size design of `pkgsolveOLGv5`. Solving the household problem is parallelized with OpenMP. Initialization header files in `src/auto/` can be automatically generated using the included R function `gencppcode()`.

A model description can be found in `solveOLG_doc_earn_link`.

## How to install
- run `R CMD INSTALL pkgsolveOLGearnlink` or
- open `pkgsolveOLGearnlink.Rproj` in RStudio and click Build -> Install.

## Author
Philip Schuster
