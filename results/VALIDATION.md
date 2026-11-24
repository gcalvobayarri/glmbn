# mixedbn 0.3.0 validation

On 24 November 2026, the same source archive passed both package checks on
Windows x64. Both runs used bnlearn 5.2.1, lpSolve 5.6.23 and nnet 7.3-20.

| R version | Command on `mixedbn_0.3.0.tar.gz` | R CMD check | Test expectations |
| --- | --- | --- | --- |
| 4.5.1 | `R CMD check` | OK, including the PDF manual | 244 passed |
| 4.6.0 | `R CMD check --no-manual` | OK | 244 passed |

Both checks finished with zero errors, warnings and notes. The packaged test
suite reported zero failures, warnings and skips. When loading testthat, R
also displayed a startup warning that its binary was built under a later
patch release of R (4.5.3 and 4.6.1 respectively).

## Installation and examples

On R 4.6.0, the README installation command built and installed mixedbn from
a copy of the repository files into a fresh user library. CRAN supplied remotes,
bnlearn and lpSolve. R supplied nnet. Both installed example scripts ran from
outside the source tree. The football example produced four match scenarios.
The quick start learned a network and completed its twelve simulation runs.
The five R usage blocks in the README also ran against the installed package.

## Regression tests

The suite checks the three scoring criteria, all four node families, arc
constraints, convergence and rejection diagnostics. Additional cases cover
binomial trial limits during prediction, zero-row prediction batches, graph
comparison with spaces or punctuation in node names, and parameter recovery
under nondefault R contrast settings.

## Reproducing the study

The full experiment script completed 54 searches on R 4.5.1 with two random
restarts per search. The resulting summary, aggregate, arc, adjacency,
parameter and rejection CSVs were byte-for-byte identical to the six files
from the original study in this directory. The original run's environment is
recorded in [session-info.txt](session-info.txt). The per-experiment results
are in [REPORT.md](REPORT.md).
