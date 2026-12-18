# cran-comments.md

## New submission

didgpu 0.1.2 follows the pretest of 0.1.1, which returned 1 ERROR and 1 NOTE.

* **ERROR, more than 2 cores in `test-parallel.R`:** the parallel tests now
  call `skip_on_cran()`.
* **NOTE, invalid file URIs in README.md:** fixed.
* **NOTE, overall checktime 21 min:** five slow test files now call
  `skip_on_cran()`. See the timing below.
* **NOTE, possibly misspelled words:** proper names (`Chaisemartin`,
  `D'Haultfoeuille`, `Callaway`, `Sant'Anna`) and `multivalued`,
  `checkpointing`, `backends`. These are correct.

## Licence and code from other packages

The package is GPL-3 (0.1.1 was submitted as MIT). It contains code adapted
from 'DRDID' (GPL-3) and 'DIDmultiplegtDYN' (MIT). Their authors are in
`Authors@R`, and `inst/COPYRIGHTS` lists the files and the MIT notice.

## Test environment

* Local Windows 11, R 4.6.0, Rtools45, without CUDA and without 'polars'.

## R CMD check results

@@RESULTS@@

## 'polars' in Suggests

'polars' is not on CRAN. It is needed only to run the reference package
'DIDmultiplegtDYN' in comparison tests, which are skipped without it.
`Additional_repositories` gives its location, as 'DIDmultiplegtDYN' does.

## CUDA is an *optional* system requirement

The package is fully functional **without** NVIDIA CUDA installed. The
pure-R and Rcpp (C++) backends provide all features and pass all tests.

The CUDA backend is detected at install time by a `configure` /
`configure.win` script and skipped cleanly when absent. The C++/R code
remains identical; only the `.cu` files are skipped from compilation
when no CUDA toolkit is found. The package installs and loads cleanly
on CUDA-less systems.

This optional system requirement is declared in DESCRIPTION:

```
SystemRequirements: GNU make; optional NVIDIA CUDA Toolkit (>= 12.0)
                    with cuBLAS and cuSOLVER for the GPU backend
```

Tests that require GPU code are guarded by both `skip_on_cran()` (a
standard testthat skip) and an internal `didgpu_has_cuda_support()`
runtime check, so they never run on CRAN's machines.

## Downstream dependencies

This is a new package; there are no reverse dependencies on CRAN.

## Repository / Maintainer

* URL:        https://github.com/JoshuaAmmons/didgpu
* BugReports: https://github.com/JoshuaAmmons/didgpu/issues
* Maintainer: Joshua Ammons <jdammons89@gmail.com>
