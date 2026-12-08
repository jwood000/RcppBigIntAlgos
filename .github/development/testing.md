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

On December 7, 2026, a fresh archive of `1f9f132` plus the six pre-SIQS changes
passed **801 testthat expectations**, with no failures, errors, warnings, or skips.
The full `R CMD check --no-manual` reported **OK**.
Environment: macOS arm64, Apple clang 17, R 4.6.1. Repository-index
access messages occurred during check. This evidence does not replace the
[hosted platform checks](../workflows/R-CMD-check.yml), especially Windows.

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
| [test-pending-partials.R](test-pending-partials.R) | One through four cofactor occurrences, mixed worker overlaps, transferred node identity, aligned vectors, and every collected relation's congruence. |
| [test-polynomial-scheduling.R](test-polynomial-scheduling.R) | Completed/overshot targets, worker limits, unsafe estimates/durations, and time-budget boundaries without spawning large pools. |
| [test-solution-search.R](test-solution-search.R) | Full deterministic basis identity and independent GF(2) checks through nullity 130; 180 searches, including useful columns beyond 64/128; cross-word cancellation; noncoprime/trivial gcd regressions; interval/worker boundaries and 56 power-cutoff cases. |

The three changed runners passed. Public divisor regressions reject counts of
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
