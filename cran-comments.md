## Resubmission

This maintenance release addresses the `gcc-UBSAN` issue reported for PTT
1.0. The same diagnostic appeared in the conditional example and two test
logs, all from one source expression in `CondGBT::find_hmap_part()`.

The expression used an unsigned counter initialized to `-1`, which wrapped
before it was used to calculate a bit-shift count. Version 1.0.1 changes that
counter to a signed integer and adds a compile-time assertion documenting the
sentinel requirement. The analogous code paths and all remaining shifts were
audited. This release also adds bounds checks for the 16-bit partition
representation and uses 64-bit node offsets.

## R CMD check results

The local undefined-behavior-sanitizer `R CMD check` result was:

- 0 errors
- 0 warnings
- 0 notes

A separate combined AddressSanitizer and UndefinedBehaviorSanitizer run of
the generated examples, API tests, and numerical regression tests completed
without sanitizer diagnostics or assertion failures. All seven visual demos
were also run under UndefinedBehaviorSanitizer and completed successfully.

The local `R CMD check --as-cran` result was:

- 0 errors
- 1 warning
- 4 notes

The warning is produced by the installed R framework header
`R_ext/Boolean.h`, whose diagnostic pragma names a warning group that the
local Apple Clang 21 compiler does not recognize. PTT's own C++ sources
compile without warnings. The notes concern unavailable network/time checks,
missing Pandoc, and an `xcrun_db` directory created by the local macOS
toolchain.

## Test environments

- Local macOS arm64, R 4.5.2, Apple Clang 21
- Local macOS arm64, R 4.5.2, Apple Clang 21 with UBSan
- Local macOS arm64, R 4.5.2, Apple Clang 21 with ASan and UBSan

## Downstream dependencies

PTT currently has no reverse dependencies on CRAN.
