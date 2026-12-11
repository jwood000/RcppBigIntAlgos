# Focused validation

Use R, C++17, GMP headers/library, and the dependencies in
[DESCRIPTION](../../DESCRIPTION). These native runners compile current production
code with `cpp11`; they add no installed entry points or CI dependencies.
They intentionally no longer adapt to historical implementations.

## Package checks

From the repository root, build and install into a temporary library:

```sh
repo_root="$PWD"
check_root=$(mktemp -d "${TMPDIR:-/tmp}/rcppbigint-check.XXXXXX")
mkdir "$check_root/library"
(cd "$check_root" && R CMD build "$repo_root")
R CMD INSTALL --library="$check_root/library" "$check_root"/RcppBigIntAlgos_*.tar.gz
R_LIBS="$check_root/library" Rscript --vanilla -e '
    library(RcppBigIntAlgos)
    library(gmp)
    cat("Loaded package:", find.package("RcppBigIntAlgos"), "\n")
    testthat::test_dir("tests/testthat", reporter = "summary", stop_on_failure = TRUE)
'
(cd "$check_root" && R CMD check --no-manual RcppBigIntAlgos_*.tar.gz)
```

Continue only after successful build/install and confirm the printed package
path. The archive includes working-tree edits. A version match alone does not
identify a build.

On December 7, 2026, a fresh archive of `e7d20a5` plus the block-scan change
passed **801 testthat expectations**, with no failures, errors, warnings, or skips.
The full `R CMD check --no-manual` reported **OK**.
Environment: macOS arm64, Apple clang 17, R 4.6.1. Repository-index
access messages occurred during check. This evidence does not replace the
[hosted platform checks](../workflows/R-CMD-check.yml), especially Windows.

## Release 1.1.2 validation (December 10, 2026)

A fresh source archive of `0336f1fc1e90e49c5c9fa874bb341840d6556824` plus
the explicit `<functional>` includes, 1.1.2 metadata/native-version bump, and
NEWS updates installed successfully into a separate temporary library.
The full suite passed **799 testthat expectations**, with no failures, errors,
warnings, or skips. The loaded package and compiled library both reported
1.1.2; installed NEWS, citation, and rendered BibTeX were checked.

`R CMD check --as-cran` completed with **0 errors, 0 warnings, and 3 NOTEs**
on macOS arm64 with Apple clang 17 and R 4.6.1. The notes concerned unavailable
remote time verification, outdated HTML Tidy/missing V8 for HTML validation,
and an `xcrun_db` temporary cache. The PDF manual passed. Remote incoming
checks were disabled with `_R_CHECK_CRAN_INCOMING_REMOTE_=false`, and package
repository indexes were inaccessible. Hosted CI and the reported Linux
Clang 23 environment were not verified in this run.

## Eight-thread RSA79 comparison

The [RSA79 input](DEFERRED_ISSUES.md#open-siqs-duplicate-relations) was fully
factored with `quadraticSieve(..., showStats = TRUE, nThreads = 8)` using fresh
libraries from `e7d20a5` and the block-scan change. Four separate R processes ran
in baseline/updated/updated/baseline order, without other test jobs running.

| Build | Total seconds, both runs | Mean collection seconds | Mean total seconds |
| --- | --- | --- | --- |
| Baseline | 69.916, 74.245 | 69.571 | 72.081 |
| 128-entry scan | 62.788, 64.309 | 60.914 | 63.549 |

All four runs processed 91,221 polynomials and retained 5,651 smooths plus 7,096
paired partials. Factors agreed, were probable primes, and reconstructed the
input exactly. Mean total time fell 11.8%; collection time fell 12.4%. These are
observed results for this input/machine, with two runs per build. Segment sizing
was unchanged; raw logs and build products remain outside the checkout.

### Segment-sizing decision (December 8, 2026)

**Retained the existing segment size.** Short collection batches favored larger
buffers, but full RSA79 comparisons did not establish a consistent benefit.
Both builds included the 128-entry scan and used eight threads. Candidate sizes
grouped complete original segments after interval rounding, preserving the
cutoff and polynomial sequence.

| Candidate entries (original: 147,456) | Baseline total seconds | Candidate total seconds | Mean total change |
| --- | --- | --- | --- |
| 442,368 (three segments) | 61.173, 69.925, 64.660 | 61.691, 63.159, 71.599 | 0.4% slower |
| 294,912 (two segments) | 67.524, 75.846 | 61.546, 77.851 | 2.8% faster |

The first comparison ran baseline/candidate/candidate/baseline/baseline/candidate;
the second ran candidate/baseline/baseline/candidate. Paired gains reversed in
both comparisons, and run-to-run variation exceeded the mean differences.
All ten runs processed 91,221 polynomials, retained 5,651 smooths and 7,096 paired
partials, and returned the same validated factors. Experimental package checks
and exact relation-payload comparisons passed. The sizing changes and their
temporary tests were removed; raw timings and experimental sources remain
outside the checkout. These results do not establish full RSA99 performance.

## Retained native checks

Run only the area changed, or all six current-source runners:

```sh
(
    for area in arithmetic ecm mpqs-root-setup pending-partials polynomial-scheduling solution-search; do
        Rscript --vanilla ".github/development/test-$area.R" || exit 1
    done
)
```

Each accepts an optional source-root argument (default `.`). Companion C++ files
contain only diagnostic wrappers and independent oracles. View sizes and relation
boundaries are verified by these checks; production indexing remains unchecked.

| Runner | Crucial evidence |
| --- | --- |
| [test-arithmetic.R](test-arithmetic.R) | Divisor encoding limits and wide byte totals; maximal perfect powers; constrained-rho conservation; nine nested ECM-to-QS handoffs with exact multiplicities; eight prime bypasses with zero factoring calls; Tonelli roots checked by modular squaring. |
| [test-ecm.R](test-ecm.R) | Complete prime tables and stage exponents; 74 worker boundaries and 41 schedules, including zero/oversized requests; scalar traversal and point arithmetic; high seeds with simulated 32-bit arithmetic; serial/threaded factor validity. |
| [test-mpqs-root-setup.R](test-mpqs-root-setup.R) | Independent GMP roots/remainders, all sieve-index fields, and log buffers across segments; preserves the known zero-residue offset quirk. |
| [test-pending-partials.R](test-pending-partials.R) | 96 candidate scans against an ordered scalar oracle, covering 128-entry boundaries, tails, strict cutoffs, and large offsets; 972 polynomials with relation congruence/alignment checks, mixed worker overlaps, and transferred node identity. |
| [test-polynomial-scheduling.R](test-polynomial-scheduling.R) | Completed/overshot targets, worker limits, unsafe estimates/durations, and time-budget boundaries without spawning large pools. |
| [test-solution-search.R](test-solution-search.R) | Full deterministic basis identity and independent GF(2) checks through nullity 130; 180 searches, including useful columns beyond 64/128; cross-word cancellation; noncoprime/trivial gcd regressions; interval/worker boundaries and 56 power-cutoff cases. |

Public divisor regressions reject counts of
`2^31`, `2^32`, and `2^64`, including signed-output doubling, before allocation.
Signed and sorted divisor cases cover representable results, including exact
serialization around magnitude-word boundaries. Native checks exercise element
and total-size limits and an accepted total above 32 bits without large allocations.

The divisor leak has a separate resource check; factorization output alone
cannot detect retained GMP limbs. Run it in a fresh serial R process against
the exact installed library:

```sh
Rscript --vanilla .github/development/test-divisor-allocations.R "$check_root/library"
```

Its [allocator counter](test-divisor-allocations.cpp) delegates to the existing
GMP callbacks and verifies zero outstanding blocks/bytes after each call batch,
with results still alive. This covers normal returns, not arbitrary R long jumps.
All 18 measurements passed with the divisor guards in place.

## Evidence retained after consolidation

The current runners passed after consolidation. Public conversion, input,
divisor, and factorization tests remain in `tests/testthat`; duplicate native
conversion and exact-division suites were removed. Relation congruence and
public factorization checks retain the essential protection for division changes.
The solver runner replaces four overlapping matrix/search runners and the
reconstruction benchmark; the ECM runner replaces five separate scripts.
Arithmetic checks share one compile rather than three independent harnesses.

Historical before/after snapshots, allocator performance experiments, repeated
benchmark tables, and chronological validation logs were retired. Resolved
bug/PR anchors and open reproductions remain in
[DEFERRED_ISSUES.md](DEFERRED_ISSUES.md); earlier tracked diagnostics are recoverable
from Git history. No production code, public tests, dependencies, or CI changed
as part of this consolidation.

Keep correctness checks deterministic: use exact `bigz` inputs, verify prime
factors and multiplicities as well as product reconstruction, and avoid timing
assertions. Report performance only for the measured workload. In particular,
no completed factorization benchmark above 100 digits or native Windows build
was established by these local diagnostics. No sanitizers were used.
