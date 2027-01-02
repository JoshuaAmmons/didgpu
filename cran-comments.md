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
  and contains code adapted from several of them, so the wording is gone and
  the credits are in place (next section).
* **Possibly misspelled words.** The Description now names the authors of
  each method: `Chaisemartin`, `D'Haultfoeuille`, `Callaway`, `Sant'Anna`,
  `Liu`, `Wang`, `Xu`, `Goodman-Bacon`, `Vazquez-Bare`, `Rambachan` and
  `Roth`. `backend` is spelled as intended. `multivalued`, `checkpointing`
  and `backends` are no longer in the Description.
* George Agbesi has joined as an author.

Other changes in this version (0.2.3):

* **Credits.** `inst/COPYRIGHTS` lists all code adapted from other packages,
  including the text of some messages from 'did', 'eventstudyr' and
  'contdid', with the MIT notices. The authors of that code are in
  `Authors@R` as contributors, with the "cph" role for the copyright holders
  that each package's licence names.
* **Title and Description.** The title no longer leads with the GPU, which
  speeds up one computation, and the Description names every estimator with
  its reference.
* **A changed default.** `didgpu_cs()` now uses the doubly robust estimator
  by default, as `did::att_gt()` does. NEWS.md says who is affected and how
  to get the earlier results.
* **Corrections.** NEWS.md lists wrong results corrected since 0.1.2, found
  by comparing every estimator with its reference package on random data.

## Licence and code from other packages

The package is now GPL-3 (0.1.2 was submitted as MIT). It contains code adapted
from 'DRDID' (GPL-3), 'TestMechs' (GPL-3 or later, on GitHub), 'did' (GPL-3),
'contdid' (GPL-3), 'DIDmultiplegtDYN' (MIT), 'fect' (MIT) and 'eventstudyr'
(MIT). Their authors are in `Authors@R`, and `inst/COPYRIGHTS` lists the files
and includes the MIT notices.

## Test environments

* Local macOS 26.6.2 (Apple M1 Pro), R 4.6.1, without CUDA.
* [RUN NEEDED: local Windows 11 with Rtools45, without CUDA, as for 0.1.2]
* [RUN NEEDED: win-builder, R-devel and R-release]
* [RUN NEEDED: R-universe results for 0.2.3]

## R CMD check results

Local `R CMD check --as-cran` on macOS, built from a fresh clone: 0 ERRORs,
1 WARNING, 2 NOTEs, in about 3 minutes, of which the tests took 98 seconds.

* NOTE, CRAN incoming feasibility: new submission, and 'polars' is in Suggests
  but not on CRAN (see below). It also reported one URL in README.md as 404:
  `https://didgpu.joshuadammons.com/chapters/12a-verification.html`, a page of
  the documentation site that is published with this version.
  [RUN NEEDED: confirm the URL resolves before submitting.]
* WARNING, top-level files: the `checkbashisms` script is not installed on
  this machine, so the configure scripts were not checked for bashisms.
  [RUN NEEDED: a check on a machine with checkbashisms, or on win-builder.]
* NOTE, HTML version of manual: HTML Tidy on this machine is too old and 'V8'
  is not installed, so HTML validation and math rendering were skipped.

[RUN NEEDED: the same check on Windows, where 0.1.2 had its checktime NOTE.]

## 'polars' in Suggests

'polars' is not on CRAN. It is needed only to run the reference package
'DIDmultiplegtDYN' in comparison tests. Those tests also call
`skip_on_cran()`, because that package uses gigabytes of memory per call.
`Additional_repositories` gives its location, as 'DIDmultiplegtDYN' does.

## CUDA is an *optional* system requirement

The package works **without** NVIDIA CUDA installed. Every feature is
available on the CPU: the pure-R backend implements all of them, and the Rcpp
(C++) backend passes the options it does not support to the R backend. The
tests that run on CRAN pass without CUDA.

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
