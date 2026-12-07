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

The factorization tests also include
[testQuadraticSieve.R](../../tests/testthat/testQuadraticSieve.R) and
[testDivisorsBig.R](../../tests/testthat/testDivisorsBig.R).

[testCorrectVersion.R](../../tests/testthat/testCorrectVersion.R) checks that
the compiled library matches the loaded package version and that mismatched
or missing native version information produces reinstall guidance.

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

## Continuous integration

The [R CMD check workflow](../workflows/R-CMD-check.yml) follows the RcppAlgos
platform matrix:

| Runner | R versions |
| --- | --- |
| `macos-15` | release |
| `windows-latest` | devel, release |
| `ubuntu-latest` | devel, release, oldrel-1, oldrel-2, oldrel-3 |
| `ubuntu-24.04-arm` | release |

On macOS, `r-hub/actions/setup-r-sysreqs@v1` installs the CRAN system-library
bundle before R setup and package dependency installation. The package needs
GMP's C++ header, `gmpxx.h`, as well as its C headers and library. The reported
`macos-latest` installation failure searched `/opt/R/arm64/include` without
finding that header; installing the native dependency bundle supplies the
files at the prefix already used by R's toolchain. Installing the R package
`gmp` alone does not supply those development headers.

The `macos-15` pin follows RcppAlgos's separate workaround for newer Apple
Clang's `-Wdeprecated-literal-operator` diagnostic. GMP's `gmpxx.h` declares
`operator"" _mpz`, `operator"" _mpq`, and `operator"" _mpf`, with whitespace
between the empty string literal and the suffix. The reported warnings name
those declarations at lines 2163, 2168, and 2175. The non-deprecated spelling
omits that space, for example `operator""_mpz`. The pin avoids the newer
compiler diagnostic while retaining the supplied GMP headers. Revisit the pin
when the newer runner's bundled headers compile cleanly. Installing the native
dependency bundle addresses the missing-header failure independently of this
warning workaround.

The [coverage workflow](../workflows/test-coverage.yml) uses Ubuntu, with
`setup-r-dependencies` managing native/R dependencies and caching. It retains
coverage installation output and uploads diagnostic artifacts on failure.
Both workflows continue to run on pushes and pull requests.

After workflow changes, confirm package installation and checks on the hosted
macOS runner and each added matrix row. Local YAML and script checks do not
establish that those hosted runs passed.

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

## ECM scheduling native regression checks

Run the development-only [runner](test-ecm-scheduling.R) from the repository root:

```sh
Rscript --vanilla .github/development/test-ecm-scheduling.R [source-root]
```

The runner extracts `SetThreadsIters()`, `LenstraECM()`, and their batch-size
constants verbatim. Unique extraction anchors must remain valid. A controlled
`InnerLoop()` records worker ranges and returns known valid divisors for selected
seeds. It uses the real thread dispatch and joins, with a mutex protecting the
recorded calls; the comparisons do not depend on worker completion order.

Cases cover serial success and failure, complete stage coverage, exclusive
upper bounds, successful clipped batches, and stopping before either another
parallel batch or a serial tail. Multiple successful workers verify that the
last successful worker in the joined batch retains priority. Thread limits
1, 2, and 8 and stage counts through the public maximum of 19 are exercised.
The runner checks parallel-batch curve accounting without changing the existing
serial-count semantics. An optional source root supports before/after checks.

All 31 cases pass with both fixes; the baseline fails 17. A variant with only
the worker-bound fix fails six cases, and one with only the early return fails
11, establishing independent coverage of the two defects.

The fixed 25-digit public ECM regression in
[testPrimeFactorizeBig.R](../../tests/testthat/testPrimeFactorizeBig.R) checks
exact factors and reconstruction with thread limits 1, 2, and 8. Separate
actual-curve instrumentation confirmed that its two-thread path exercises
both the clipped worker bounds and a successful batch followed by an unnecessary
serial tail in the baseline. The native scheduler cases detect these behaviors
without relying on timings or full large-number factorizations.

This runner uses the existing manual `cpp11::cpp_source()` prerequisites below.
It adds no installed entry point, CI dependency, timing assertion, or sanitizer;
`.github` remains excluded from the package archive.

## ECM bit traversal native regression checks

Run the development-only [runner](test-ecm-bit-traversal.R) from the repository
root:

```sh
Rscript --vanilla .github/development/test-ecm-bit-traversal.R [source-root]
```

The optional source root defaults to the working directory. The runner extracts
`ecm_add()`, `ecm_double()`, and `ecm_multiply()` verbatim; unique source anchors
must remain valid. It also compiles the same traversal against symbolic
addition/doubling to independently verify scalar bit order and the number of
ladder steps. Cases include zero and one, small scalars, powers of two and their
neighbors across 32/64-bit boundaries, and sparse/dense/alternating scalars up
to 65,000 bits. Fixed pre-change projective-coordinate fixtures check the actual
curve arithmetic as well as the symbolic traversal.

This runner uses the existing manual `cpp11::cpp_source()` prerequisites listed
below. It adds no installed package entry point, CI job, or package dependency;
`.github` remains excluded from the source archive. There are no timing
assertions or sanitizers. The public regression in
[testPrimeFactorizeBig.R](../../tests/testthat/testPrimeFactorizeBig.R) verifies
exact factors and reconstruction of a fixed input with one and two threads.
A baseline statistics run confirmed it survives initial rho and reaches ECM.

The runner also checks point addition against independent exact R/GMP
arithmetic, including negative and zero differences and large operands.
An additional sequence retains the same four scratch objects across nine
additions with alternating operand sizes, signs, and zeros, checking every
result independently. All scratch arguments must be distinct from each other
and from the helper inputs; both production call sites satisfy this contract.
For a development-only allocation comparison, run this in a fresh serial
R process:

```sh
Rscript --vanilla .github/development/test-ecm-allocations.R [source-root]
```

The [allocation runner](test-ecm-allocations.R) extracts the production ECM
helpers and reuses the divisor allocation-counter callbacks. After warmup,
it reports allocation/reallocation/free counts for three repeated 4,096-bit
scalar multiplications at 335-, 666-, and 1,001-bit moduli. The local
scratch-reuse comparison reduced 24,570 allocation/free pairs per fixture
to zero, with no reallocations in either version. These observations are
not portable thresholds or end-to-end timing results. The existing manual
dependencies and extraction-anchor requirements apply; no CI dependency or
installed entry point is added.

## MPQS sieve-root setup native regression checks

Run the development-only [runner](test-mpqs-root-setup.R) from the repository root:

```sh
Rscript --vanilla .github/development/test-mpqs-root-setup.R [source-root]
```

It extracts `SieveListsInit()`, the production integer inverse, and the sieve
index methods. Unique extraction anchors must remain valid. A GMP oracle
computes the two roots using full-size coefficients and `mpz_invert()`,
independently of the production fixed-width products and signed inverse.

The 900 arithmetic cases cover signed and zero coefficients, residues at zero,
one, and `p - 1`, both inverse signs, and primes through `INT_MAX`. These
boundary cases capture the arguments passed to `InitialSet()` without running
its unrelated legacy offset arithmetic near the integer limit. Real index and
log-buffer comparisons use bounded primes and segment sizes: 244 cases check
5,188 prime/segment states, both sieve branches, skipped prefixes, empty suffixes,
and four consecutive segments. The existing zero-lower-bound-residue quirk is
explicitly retained; this optimization does not fix that separate issue.

Both the baseline and optimized implementations pass. A temporary variant using
truncating rather than floor remainder for negative `B` fails the GMP oracle.
The existing exact-division runner also produces identical complete relation
snapshots before and after the change, and the fixed serial/parallel
`quadraticSieve()` regression supplies public integration coverage.

The optimization relies on positive factor-base primes and canonical stored
roots, with positive `A` invertible modulo each prime. Production supplies
`A = q^2` using a polynomial prime larger than every factor-base prime. For
32-bit `int` primes, the signed products have magnitude below `2^62`.

These checks use the existing manual development dependencies. They add no
package entry point, CI dependency, timing assertion, or sanitizer. `.github`
remains excluded from the package archive.

## Exact-division native regression checks

Run the development-only [runner](test-exact-division.R) from the repository
root:

```sh
Rscript --vanilla .github/development/test-exact-division.R [source-root] [results.rds]
Rscript --vanilla .github/development/test-constrained-rho.R [source-root]
```

The exact-division runner extracts the production trial-division and Pollard
rho helpers, and compiles the actual MPQS polynomial collector with its sieve
and Tonelli–Shanks helpers. Unique extraction anchors must remain valid.
Temporary wrappers check divisibility independently before each changed exact
division. The 17 factorization cases check known prime multiplicities and
reconstruction, including repeated powers, prime residuals, recursive splits,
and unit inputs. Six MPQS collections exercise 72 polynomials over small and
79-digit inputs, negative candidates, repeated factors, and multiple sieve
segments. All smooth, paired, and unmatched relations are checked modulo the
input. The separate constrained-rho runner retains its 88 partial-progress,
resumption, multiplier, and pre-existing-factor checks.

For a full before/after comparison, run the exact-division script against each
source tree in separate R processes, supplying different result-file paths.
Compare them with `identical(readRDS(before), readRDS(after))`. These snapshots
include factor lists, multiplicities, residuals, and every collected relation;
diagnostic call counts are excluded. Both versions must also pass the
mathematical checks. The current fixtures produced identical snapshots before
and after the substitution, with 4,840 checked unsigned divisions and 46
checked big-integer divisions in the updated helpers.

Only divisions immediately justified by a GMP divisibility predicate or GCD
are changed. The root-guided MPQS `do` loop retains general division: exactness
at root-offset boundaries needs separate investigation. A helper-level
counterexample exists when an odd sieve prime divides the interval's lower
bound; no public API reproduction has been established. These fixtures use a
power-of-two lower bound and do not claim coverage of that separate issue.

This runner uses the existing manual `cpp11::cpp_source()` prerequisites below.
It adds no package entry point, CI dependency, timing assertion, or sanitizer.

## Constrained Pollard rho native regression checks

Run the internal helper checks from the repository root:

```sh
Rscript .github/development/test-constrained-rho.R
```

The [runner](test-constrained-rho.R) extracts `PollardRhoWithConstraint()`
verbatim from the current source, includes the production `Primes.h`, and
uses `cpp11::cpp_source()` to compile a temporary test wrapper. It adds no
entry point to the installed package. Both extraction anchors must remain
unique; source changes that invalidate them fail the check.

In addition to the package dependencies, `cpp11::cpp_source()` needs `brio`,
`callr`, `cli`, `decor`, `desc`, `glue`, `tibble`, and `vctrs`. These are
prerequisites for running the development script manually. The runner is not
invoked by CI or `R CMD check`.

The 88 cases cover exhaustion before a split, recursive exhaustion, partial
progress inside recursion, successful completion, a zero budget, and resuming
the returned residual. They check exact residuals and prime multiplicities,
reconstruction, multipliers `1`, `2`, `3`, and `6`, and preservation of existing
factor entries. The iteration limit retains its existing per-call semantics;
it is not a global operation budget.

The same regressions cover replacing difference reductions with absolute
values in Pollard rho. Signs do not affect the accumulated product's GCD;
its existing modular reduction remains. A development comparison produced
identical factorization snapshots and constrained-rho difference/GCD traces,
including negative and zero differences, partial budgets, and resumption.
No performance threshold is asserted.

An optional source-root argument runs the same tests against another checkout:

```sh
Rscript .github/development/test-constrained-rho.R /path/to/baseline
```

Keep these native fixtures distinct from public API reproductions. Public
entry points remove small factors first and do not expose the helper's limit.

## Parallel polynomial scheduling native regression checks

Run the development-only scheduler checks from the repository root:

```sh
Rscript --vanilla .github/development/test-polynomial-scheduling.R
```

The [runner](test-polynomial-scheduling.R) extracts `SetThreadsPolys()`
verbatim from the current source, along with its minimum-polynomial constant,
and includes the production timing constants from `StatsUtils.h`. Extraction
anchors must remain unique. It compiles a temporary wrapper with
`cpp11::cpp_source()` using the manual development prerequisites listed above.
It adds no entry point to the package and is not invoked by CI or `R CMD check`.

The 52 cases cover completion, overshoot, logarithm-domain boundaries, nearly
equal large counts, estimate range limits, worker limits, invalid timing, and
the 15/30-second batch caps. Timing cases check the seconds-based policy,
including fractional ticks and values on both sides of the one-polynomial
limit. They do not require historical integer-clock truncation. Additional
cases cover nonfinite estimates, floating overflow/underflow, large bounded
counts, and coarse/fine clocks converted to seconds.
Each result must either clear both scheduling outputs for
serial fallback or produce a nonempty parallel batch with a bounded product.
Floating invalid-operation and division-by-zero flags are also checked; no
sanitizer instrumentation is used.

For an old source tree containing the unchecked conversion, use:

```sh
Rscript --vanilla .github/development/test-polynomial-scheduling.R \
    /path/to/baseline --checked-baseline
```

This mode replaces only the original remaining-count declaration with a
checked conversion wrapper. It retains the extracted arithmetic and rejects
nonfinite or out-of-range values before casting. It permits negative fractions
that truncate to zero, as C++ does. The comparison is an instrumented arithmetic
diagnostic, not an execution of the original undefined conversion or a
public-API crash reproduction. Default mode refuses the known unchecked
declaration if the flag is omitted. Synthetic cases involving arithmetic
hazards beyond this conversion guard remain fixed-only. Historical sources
may also fail timing-policy expectations because they truncate clock ticks.

The ordinary package regression in
[testQuadraticSieve.R](../../tests/testthat/testQuadraticSieve.R) separately
checks exact factors and input reconstruction for a fixed 162-bit semiprime
with one and two threads. Its parallel call reaches MPQS worker batches;
helper boundary coverage remains in the manual runner. Record measured
before/after results in [DEFERRED_ISSUES.md](DEFERRED_ISSUES.md).

## GMP divisor allocation diagnostics

After building an isolated installation, run from the repository root:

```sh
Rscript --vanilla .github/development/test-divisor-allocations.R \
    "$check_root/library"
```

The optional argument is a library root containing the installed
`RcppBigIntAlgos` package, not its source directory. The
[runner](test-divisor-allocations.R) prints and verifies the loaded package
path. Use distinct libraries for baseline and fixed builds: a version number
alone cannot distinguish two local builds. Without an argument, the runner
uses the default R library search path.

Run each measurement suite in a fresh, isolated R process; do not source it
into an existing session. The runner compiles its companion
[allocator counter](test-divisor-allocations.cpp) using `cpp11::cpp_source()`
and the same manual development dependencies listed for the rho runner above.
It needs the GMP headers and library available to R's compiler and adds
`-lgmp` to the temporary wrapper's link flags.

The counter temporarily wraps GMP's process-wide allocation callbacks,
delegates to the original allocators, and restores them on exit. Inputs are
prepared and paths warmed before measurement. Nine positive, negative,
many-divisor, exact multiword, unit, and mixed-vector inputs are each measured
at one and 100 serial public API calls (`nThreads = 1L`). The last returned R
value remains alive when outstanding GMP blocks and bytes are checked.
Positive allocation counts guard against observing a different GMP library;
size mismatches or nonzero outstanding allocations fail the diagnostic.

This checks ordinary successful calls. It does not inject exceptions or
establish cleanup across arbitrary R long jumps. Review automatic ownership
separately for C++ exception unwinding. The files remain development-only,
excluded from the package archive and not invoked by CI or `R CMD check`.
No sanitizer or additional CI dependency is needed.

For performance comparisons, use the README's exact input in a separate R
process without allocation instrumentation:

```r
n <- gmp::as.bigz(2)^100 * gmp::as.bigz(3)^100 * gmp::as.bigz(5)^100
invisible(RcppBigIntAlgos::divisorsBig(1000L))
invisible(gc())
timing <- system.time(result <- RcppBigIntAlgos::divisorsBig(n))
stopifnot(length(result) == 1030301L, result[1L] == 1, tail(result, 1L) == n)
print(timing)
```

Select the intended library before loading the package. Alternate several
fresh-process runs of both builds using identical toolchains and flags, and
compare complete outputs outside the timed call. Record medians and any
cleanup cost; keep timing assertions out of correctness tests. Results and
source revisions belong in [DEFERRED_ISSUES.md](DEFERRED_ISSUES.md).

The divisor regression suite also checks squarefree and mixed-multiplicity
inputs against direct integer divisibility enumeration, including negative
results. Existing exact prime-power and three-prime fixtures cover multiword
values, resets between prime bases, and sorted output. The incremental-power
implementation returned zero outstanding GMP allocations in all 18 diagnostic
measurements, matching the baseline.

## Tonelli-Shanks native regression checks

Run the internal root checks from the repository root:

```sh
Rscript --vanilla .github/development/test-tonelli-shanks.R
```

The [runner](test-tonelli-shanks.R) includes the current production
`TonelliShanks.cpp` unchanged in a temporary `cpp11::cpp_source()` wrapper.
It requires the manual development dependencies listed for the rho runner,
plus GMP's headers and library. An optional source-root argument runs the
same checks against another checkout; the helper declaration must be unique.

The cases exhaust nonzero quadratic residues for odd primes through 257,
with reduced and non-reduced inputs, and check their modular squares.
Twenty-two exact-root fixtures recorded from baseline `6ff4e51` additionally
cover all odd prime residue classes modulo 8, nonresidue searches requiring
candidates up to 11, and 16-, 40-, and 101-digit prime moduli. These preserve
which of the two roots the existing algorithm selects. Nine additional exact
roots recorded from baseline `7001eaf` use 96-, 192-, and 384-bit prime moduli
with `v2(p - 1)` equal to 10, 16, and 32. They cover immediate termination,
repeated updates, and searches reaching `r - 1`. All 6,313 cases, including
31 exact roots, pass before and after reusing successive modular squares and
the already-computed correction factor. The first nonresidue, selected roots,
and fast branches remain unchanged.

The existing fixed 162-bit semiprime regression in
[testQuadraticSieve.R](../../tests/testthat/testQuadraticSieve.R) checks exact
factors and reconstruction through MPQS in serial and parallel. The native
runner supplies direct coverage of the root-selection branches; it adds no
installed entry point and remains excluded from the package archive and CI.
No timing assertion, sanitizer, or additional CI dependency is used.

## Matrix workspace native regression checks

Run the development-only [runner](test-matrix-workspaces.R) from the repository
root:

```sh
Rscript --vanilla .github/development/test-matrix-workspaces.R [source-root] [results.rds]
```

The runner extracts `ReduceMatrix()` and `ProcessFreeMat()` verbatim into a
temporary `cpp11::cpp_source()` wrapper. Unique extraction anchors must remain
valid. It uses the same manual development prerequisites as the other native
runners and adds no installed entry point or CI dependency.

Twelve positive-rank fixtures cover sparse and dense index lists, empty columns,
changing back-substitution dependencies, full-rank and rank-deficient matrices,
column permutations, and widths immediately below, at, and above one and two
bitset words. Independent byte-matrix elimination checks rank and row space;
nullspace checks verify zero products and the identity on free columns. The
small triangular fixture also checks exact reduced rows and basis entries.

For before/after comparisons, run against both source trees with different
result paths and compare `identical(readRDS(before), readRDS(after))`. These
snapshots include every reduced row, column permutation, free column, and basis
entry. Both versions pass all fixtures and produce identical snapshots when
reusing the three temporary index vectors. This runner stays development-only,
with no timing assertion or sanitizer.

## Solution-search native regression checks

Run the internal dependency checks from the repository root:

```sh
Rscript --vanilla .github/development/test-solution-search.R [source-root]
```

The [runner](test-solution-search.R) extracts `GetSolution()` verbatim from
production source and compiles it in a temporary `cpp11::cpp_source()` wrapper.
For older sources, it also includes `MyIntToBit()` and adapts the wrapper to the
previous helper signature. All extraction anchors must remain unique; an
optional source root permits the same cases to check the baseline. It uses the
manual development dependencies listed for the rho runner and GMP's headers
and library, without an installed test entry point or CI changes.

The R oracle computes selection with matrix multiplication modulo two and
exponents with column sums, then independently reconstructs the GCD result.
Cases cover empty selections, overlapping basis rows and XOR cancellation,
useful and trivial dependencies, odd parity including the sign column,
rectangular matrices, zero columns, and full exponent sums exceeding 255.
The zero-exponent cases include an all-zero exponent vector (the empty
product must remain one) and inactive columns before and after an active
factor. All 172 cases pass before and after replacing the temporary bit-vector
allocation with direct sampling-mask traversal.
Unsigned-long boundary masks also check that higher basis rows remain
unselected under the existing sampling policy. Every call verifies that only
its designated thread's result and factor slots can change.

The existing fixed 162-bit serial/parallel MPQS regression supplies public
integration coverage. The native runner remains development-only and excluded
from the package archive and CI. It makes no timing assertions and does not
change or test a wider dependency-sampling policy.

## Sampled nullspace basis native regression checks

Run the development-only [runner](test-sampled-basis.R) from the repository root:

```sh
Rscript --vanilla .github/development/test-sampled-basis.R [source-root] [results.rds]
```

The runner extracts the production matrix reduction, back-substitution, and
solution helpers, plus the basis preparation and sample generation block from
`SolutionSearch()`. Extraction anchors must remain unique. An independent
byte-matrix Gauss-Jordan oracle constructs the full basis, then checks the stored
prefix, nullspace products, and free-column identity. The original nullity,
sampling limit, sample count, and sample order are also checked. Both native
runners accept the previous helper signature for before/after comparisons.

Cases cover one free variable, nullities immediately below, at, and above the
mask width, and larger nullities; contiguous and noncontiguous free columns;
and thread counts 1, 2, and 8. Zero, low-bit, highest-bit, and combined masks
reach the actual `GetSolution()` helper. The native copy uses the production
mask type unchanged. A supplemental copy substitutes a 32-bit mask type and
matching unsigned-one literals to exercise that boundary on a 64-bit-long host;
this is not another platform's ABI or standard-library validation.

Run both source trees with separate result paths and compare
`identical(readRDS(before), readRDS(after))`. Snapshots retain the sampleable
basis prefix, original nullity, sampling limits and sequences, selections, and
factor results; omitted rows are excluded from the comparison. The runner
reports stored and full basis sizes separately so the intended storage reduction
can also be checked. The original, capped, and final sources pass all 60 setup
cases and 300 dependency checks with identical snapshots, including after direct
mask traversal and native sampling-limit calculation. On the local 64-bit-long
host, the native and simulated fixtures together store 168,600 basis bytes after
the cap, versus
246,672 before it, matching the independently calculated capped size. These
fixture totals are not a peak-memory or end-to-end timing measurement.

These diagnostics use the existing manual native-test prerequisites and add no
installed entry point, CI dependency, timing assertion, or sanitizer.

## Perfect-power native regression checks

Run the internal reduction checks from the repository root:

```sh
Rscript --vanilla .github/development/test-perfect-powers.R [source-root]
```

The [runner](test-perfect-powers.R) extracts `GetPower()` verbatim and includes
its production prime table in a temporary `cpp11::cpp_source()` wrapper.
Both extraction anchors must remain unique. It uses the manual development
dependencies listed for the rho runner and GMP's headers and library; an
optional source root permits the same checks against the baseline.

Expected primitive bases and maximal exponents follow from known prime
factorizations, rather than another copy of the root-search algorithm.
Cases cover mixed and repeated prime exponents, nested powers, non-powers
adjacent to small powers, and powers of a 120-digit composite base. Exponents
3989, 4001, and 8002 exercise the prime-table boundary and fallback search.
Every case checks the reduced base, returned exponent, and reconstruction.
Zero, one, and negative inputs are outside this internal helper's calling
contract and are not passed to it.

The existing public perfect-power multiplicity regressions provide package
integration coverage. This optimization uses `mpz_root()`'s exactness return
without changing the search or multiplier propagation. The native runner is
excluded from package archives and CI and has no timing assertions, sanitizer,
new CI dependencies, or installed test entry point.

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
