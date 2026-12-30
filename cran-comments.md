# cran-comments.md

## New submission

This is a new submission. It replaces 0.1.2, which went through the
pre-tests on 2026-05-29 with one NOTE on each platform. Changes since:

* **Overall checktime 21 min > 10 min (Windows).** My reply of 2026-05-29 put
  this down to CUDA compilation. That was wrong: CUDA is not compiled on
  CRAN's machines, and the time was spent in the tests. The slow tests, and
  those that run 'DIDmultiplegtDYN', now call `skip_on_cran()`. Timing is below.
* **"Clean-room reimplementation".** The DESCRIPTION, and my reply, called the
  package this. It was written against the source of the reference packages
  and contains code adapted from three of them, so the wording is gone and the
  credits are in place (next section).
* **Possibly misspelled words.** `Chaisemartin`, `D'Haultfoeuille`, `Callaway`
  and `Sant'Anna` are the authors of the methods. `multivalued`,
  `checkpointing` and `backends` are spelled as intended.
* George Agbesi has joined as an author.

## Licence and code from other packages

The package is now GPL-3 (0.1.2 was submitted as MIT). It contains code adapted
from 'DRDID' (GPL-3), 'TestMechs' (GPL-3, on GitHub), 'DIDmultiplegtDYN' (MIT)
and 'fect' (MIT). Their authors are in
`Authors@R`, and `inst/COPYRIGHTS` lists the files and the MIT notice.

## Test environment

* Local Windows 11, R 4.6.0, Rtools45, without CUDA, with and without 'polars'.
* R-universe: Windows, macOS and Linux, on x86_64 and arm64, with R-devel (not
  macOS), R-release and R-oldrel (not Linux). All OK; `R CMD check` takes 4 to
  5 minutes.

## R CMD check results

`R CMD check --as-cran`: 0 ERRORs, 1 WARNING, 2 NOTEs, in about 4.5 minutes (the
tests take about 2).

* **NOTE, CRAN incoming feasibility:** new submission, and 'polars' is in
  Suggests but not on CRAN (see below).
* **WARNING, PDF version of manual, and NOTE, `didgpu-manual.tex`:** both come
  from my machine, which has no `makeindex`. The check "PDF version of manual
  without index" is OK.

## 'polars' in Suggests

'polars' is not on CRAN. It is needed only to run the reference package
'DIDmultiplegtDYN' in comparison tests. Those tests also call
`skip_on_cran()`, because that package uses gigabytes of memory per call.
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

Tests that need a GPU are skipped when the package was built without CUDA,
so they do not run on CRAN's machines.

## Downstream dependencies

This is a new package; there are no reverse dependencies on CRAN.

## Repository / Maintainer

* URL:        https://github.com/JoshuaAmmons/didgpu
* BugReports: https://github.com/JoshuaAmmons/didgpu/issues
* Maintainer: Joshua Ammons <jdammons89@gmail.com>
