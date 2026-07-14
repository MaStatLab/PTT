## R CMD check results

The final local `R CMD check --as-cran` result was:

- 0 errors
- 1 warning
- 4 notes

The warning is produced by the installed R framework header
`R_ext/Boolean.h`, whose diagnostic pragma names a warning group that the
local Apple Clang 21 compiler does not recognize. PTT's own C++ sources
compile without warnings. This diagnostic is specific to the local R/compiler
combination and is not suppressed by the package.

The notes are local-environment limitations rather than package issues:

- the current time could not be verified;
- Pandoc was unavailable for checking `README.md` and `NEWS.md`;
- the installed HTML Tidy was too old for manual validation; and
- the macOS toolchain left an `xcrun_db` directory in the temporary directory.

All examples, tests, compiled-code checks, and the PDF manual check passed.
All seven installed visual demos were also run manually and completed
successfully.

## Test environments

- Local macOS arm64, R 4.5.2, Apple Clang 21

## Downstream dependencies

This is a new CRAN submission, so there are no reverse dependencies on CRAN.
