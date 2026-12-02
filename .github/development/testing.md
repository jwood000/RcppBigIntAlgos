# Testing and reproductions

## Build and test an isolated installation

The package needs R, a C++ toolchain, the GMP headers and library, and the R
packages declared in [DESCRIPTION](../../DESCRIPTION). The test runner loads
`testthat`, `RcppBigIntAlgos`, and `gmp` explicitly. In particular, the test
files use unqualified GMP helpers such as `as.bigz()` and `nextprime()`.

From the repository root, use a temporary build directory and library:

```sh
repo_root="$PWD"
check_root=$(mktemp -d "${TMPDIR:-/tmp}/rcppbigint-check.XXXXXX")
mkdir "$check_root/library"

(
    cd "$check_root" || exit 1
    R CMD build "$repo_root"
)

R CMD INSTALL --library="$check_root/library" \
    "$check_root"/RcppBigIntAlgos_*.tar.gz
```

Continue only if the build and installation succeed. The source archive uses
the current working-tree contents, including local changes. Record the base
commit and diff when comparing results before and after a fix.

Run the complete test directory against that installation:

```sh
R_LIBS="$check_root/library" Rscript --vanilla -e '
    library(RcppBigIntAlgos)
    library(gmp)
    cat("Loaded package:", find.package("RcppBigIntAlgos"), "\n")
    testthat::test_dir("tests/testthat", reporter = "summary",
                       stop_on_failure = TRUE)
'
```

The package path printed by this command should point into the temporary
library. The shell remains in the repository root after the build subshell.

For focused factorization work, replace the `test_dir()` call with:

```r
testthat::test_file("tests/testthat/testPrimeFactorizeBig.R",
                    reporter = "summary", stop_on_failure = TRUE)
```

The other current files are
[testQuadraticSieve.R](../../tests/testthat/testQuadraticSieve.R) and
[testDivisorsBig.R](../../tests/testthat/testDivisorsBig.R).

A package-level check is a separate validation step. When needed, use the
same archive and temporary directory:

```sh
(
    cd "$check_root" || exit 1
    R_LIBS="$check_root/library" R CMD check RcppBigIntAlgos_*.tar.gz
)
```

Record the resulting check status and any unavailable check prerequisites.
A passing `testthat` suite alone is not a completed `R CMD check`.

## Factorization regression checks

Use exact inputs, such as decimal strings converted with `gmp::as.bigz()`.
Construct large products and powers only after converting to `bigz` so the
fixture does not first pass through rounded double arithmetic.

For known prime-factor fixtures, check both the expected sorted factors with
their multiplicities and exact product reconstruction. Reconstruction alone
would also accept a result containing the original composite number. Existing
sign and unit conventions still apply to negative inputs and `1`.

For dispatch or exponent-propagation changes, choose a fixture that reaches
the affected stage. In particular, the extended Pollard-rho regression in
[testPrimeFactorizeBig.R](../../tests/testthat/testPrimeFactorizeBig.R) calls
`primeFactorizeBig()` with extended rho enabled. `quadraticSieve()` and
`skipPolRho = TRUE` bypass that extended call, although the initial bounded
rho pass still runs.

The current fixture covers exponents 1, 2, 3, and 6, plus small factors removed
before power extraction. Comparing it with the pre-fix build demonstrates
that it detects the lost multiplier. The observed before/after results are
recorded in [DEFERRED_ISSUES.md](DEFERRED_ISSUES.md).

Use fixed inputs for regressions and keep timing assertions out of correctness
tests. For threaded algorithm changes, compare known factor lists and products
in serial and parallel runs as appropriate to the changed path.

## Native diagnostics and performance studies

Run crash reproductions in separate R processes. For native helpers, retain
the small harness and its exact source revision or extraction method. An
isolated arithmetic sanitizer result establishes that calculation; record a
full-package sanitizer build separately if one is performed.

Use allocation accounting or a leak checker to validate GMP ownership fixes.
R garbage collection alone does not demonstrate that native GMP allocations
have been released.

Before changing MPQS or introducing SIQS, record a fixed input corpus and
measure polynomial setup, sieving, candidate division, relation merging,
linear algebra, and relevant memory use. Record thread counts, toolchain,
hardware, source revision, and benchmark procedure with the results. The
existing `showStats` output provides broad timings; finer measurements need
explicit instrumentation.
