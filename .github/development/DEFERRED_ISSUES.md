# Deferred investigations and development backlog

Recorded December 1, 2026. The initial review used commit
`8765554ec8c11ce4a515d00f93523a78b98b99ca`; subsequent fixes and their
validation are recorded below. Entries are ordered by
correctness impact, then by the groundwork needed for SIQS.

These are local development records. Add GitHub issue and pull-request links
when available, and update the status after review, merge, or release. A local
fix is not a claim that a released package contains it. Validation commands
belong in [testing.md](testing.md).

## Perfect-power multiplicities in extended Pollard rho

Status: Resolved in main; merged in [PR #5](https://github.com/jwood000/RcppBigIntAlgos/pull/5) (`d0384ba`); not yet released
Priority: High
Evidence: Public API reproduction and a failing-before/passing-after regression

The extended call to `PollardRhoWithConstraint()` in
[PrimeFactorUtils.cpp](../../src/PrimeFactorUtils.cpp) passed a multiplier of
`1` after `GetPower()` had reduced the remaining number to its base. The
reported square consequently returned `p, q` instead of `p, p, q, q`:

```r
library(RcppBigIntAlgos)
library(gmp)
p <- as.bigz("100000000003")
q <- as.bigz("100000000000000000000000000000000000000000000000000000000000000049")
n <- (p * q)^2
f <- primeFactorizeBig(n)
prod(f) == n
# FALSE before the fix; TRUE after the fix
```

The maintainer changed only the extended call's final argument to `myPow`.
The first rho call still correctly uses `1`: it runs before perfect-power
extraction and counts repeated factors directly from the unreduced cofactor.

Ten expectations in
[testPrimeFactorizeBig.R](../../tests/testthat/testPrimeFactorizeBig.R)
cover powers `1`, `2`, `3`, and `6`, plus small factors removed before power
extraction. They check exact factors and reconstruction of the input. The
pre-fix build fails eight expectations; the two exponent-one controls pass.
A fresh build with the fix passes all 65 expectations across 11 test blocks,
with no failures, errors, or warnings, using R 4.6.1 / Apple Clang 17 on
macOS arm64. This was a build and test-suite run, not a full `R CMD check`,
cross-platform check, or sanitizer package run.

Next step: Include the fix in the next release and record its version here.

## Negative one crashes divisor generation

Status: Resolved in main; merged in [PR #8](https://github.com/jwood000/RcppBigIntAlgos/pull/8) (`f1d3a56`); not yet released
Priority: High
Evidence: Public API reproduction and a failing-before/passing-after regression

Before the fix, `divisorsBig(-1)` terminates R with a segmentation fault.
The expected result is a `bigz` vector containing `-1, 1`, consistent with
other negative inputs.
The following command reproduced the crash on the review baseline; run it in
a separate process until the fix is present:

```sh
Rscript --vanilla -e 'library(RcppBigIntAlgos); print(divisorsBig(-1))'
```

`FactorNum()` in [DivisorsUtils.cpp](../../src/DivisorsUtils.cpp) previously
special-cased positive one before normalizing the sign. Negative one then
produced empty factor arrays, which reached `QuickSort()` and `lengths[0]`.
The fix handles `abs(val) == 1` before factorization and sorting, returning
`-1, 1` for negative one and preserving the existing result for positive one.

Forty-three new expectations in
[testDivisorsBig.R](../../tests/testthat/testDivisorsBig.R) cover numeric,
integer, character, and `bigz` inputs; mixed vectors and named lists; options;
and the existing positive-one and zero behavior. Both the minimal reproducer
and the new regression tests terminate the old installed build with SIGSEGV
when run in separate R processes.

A clean installation of the fix passes all 114 test expectations with no
failures, errors, or warnings, using R 4.6.1 / Apple Clang 17 on macOS arm64.
`R CMD check --no-manual` finishes with `Status: OK`. Repository index access
was unavailable during the check; installed dependencies were sufficient.
This does not include hosted CI, `--as-cran`, or sanitizer validation.

Next step: Include the fix in the next release and record its version here.

## Malformed bigz payloads bypass input validation

Status: Resolved in main; merged in [PR #10](https://github.com/jwood000/RcppBigIntAlgos/pull/10) (`cb6c36f`); not yet released
Priority: High
Evidence: Public API reproduction, source review, and regression coverage
Issue: [#9](https://github.com/jwood000/RcppBigIntAlgos/issues/9)

The original GMP conversion paths trusted raw headers, signs, and magnitude
lengths without checking that the required bytes existed. For example, a
`bigz` payload with sign code `2` was accepted and factored. Vector decoding
also advanced by the decoded integer's size, causing leading zero magnitude
words to misalign subsequent elements.

The fix adapts RcppAlgos commit `afb0291` in
[GmpConvert.cpp](../../src/GmpConvert.cpp). It validates headers and
element counts before vector allocation, reads metadata with `memcpy`, checks
sign codes and magnitude bounds before importing, and advances by encoded
word counts. The factorization and divisor entry points and the standard
vector converter use the shared header validation.

For compatibility, a sign code of `0` still leaves a nonzero magnitude
positive; the regression tests make that policy explicit. Public entry points
dispatch to the scalar converter only for count `1` and always allow negative
values. Its defensive length rejection and `negPoss == false` branch are
therefore covered by source review, not by these public-API tests.

Seven new test blocks with 249 expectations in
[testGmpConvert.R](../../tests/testthat/testGmpConvert.R) cover malformed
headers, counts, signs, and truncated records; sign-zero compatibility; padded
encodings, including zero followed by a nonzero value; exact signed large
integers; names; empty inputs; trailing bytes; and existing `bigz` missing-value
errors across `primeFactorizeBig()`, `quadraticSieve()`, and `divisorsBig()`.
The scalar integer/logical missing-value and indeterminate empty-result defects
below remain separate issues.

The December 2, 2026 review of the local changes on `f1d3a56` found no
actionable defects against issue #9's acceptance criteria. A clean
source-archive `R CMD check --no-manual`, including the follow-up edge cases,
finished with `Status: OK` using R 4.6.1 on macOS arm64. The full test suite
passed all 363 expectations across 24 test blocks, with no failures, errors,
warnings, or skipped tests. Repository indexes were unavailable during the
check; installed dependencies were sufficient.
No sanitizers were run, and this validation did not include `--as-cran` or
cross-platform testing.

Next step: Include the fix in the next release and record its version here.

## Constrained Pollard rho can discard unfinished cofactors

Status: Resolved in main; merged in [PR #14](https://github.com/jwood000/RcppBigIntAlgos/pull/14) (`b64e1db`); not yet released
Priority: High
Evidence: Failing-before/passing-after native regressions; no public API reproduction established
Issue: [#13](https://github.com/jwood000/RcppBigIntAlgos/issues/13)

`PollardRhoWithConstraint()` in
[PrimeFactorUtils.cpp](../../src/PrimeFactorUtils.cpp) divides a composite
factor `t` out of `n` before recursively factoring `t`. Previously, if recursion
exhausted its budget with `t > 1`, that unfinished cofactor was discarded.

A standalone harness using the helper copied verbatim from the baseline ran:

```cpp
mpz_class n = 12;
std::vector<mpz_class> factors;
std::vector<std::size_t> lengths;
PollardRhoWithConstraint(n, 1, factors, lengths, 1, 1);
```

It returned residual `n = 1`, factors `[3]`, and multiplicities `[1]`. The
factor `4` was lost. This deliberately small-budget helper case is not a
public API reproducer: the R entry point removes small factors first and
uses a larger rho budget.

The fix multiplies only the unfinished recursive residual back into `n` and
returns immediately. Factors already emitted by recursion remain accounted
for, and the caller does not repeatedly retry the same unfinished split.
The reproducer now returns `n = 4`, factors `[3]`, and multiplicities `[1]`,
which reconstructs `12`. A zero iteration limit now returns without work.
The existing per-call budget semantics are otherwise unchanged.

The [native regression runner](test-constrained-rho.R) compiles the production
helper verbatim in a temporary test wrapper. All 88 cases pass with the fix;
48 fail and 40 pass against baseline `0ce8cf0`. Coverage includes exhaustion
before a split, recursive exhaustion, ordinary and recursive partial progress,
successful completion, zero budgets, unit input, and resumed factorization.
Each case runs with multipliers `1`, `2`, `3`, and `6`, both with and without
pre-existing factor entries. Checks cover prime factors, exact multiplicities,
residuals, and reconstruction. In particular, input `8112` with limit `2`
retains residual `169` after emitting factors inside recursion.

These native checks are retained as a manual development tool and are not
invoked by CI or `R CMD check`. No test-only entry point is added to the
installed package. Commands and development dependencies are documented in
[testing.md](testing.md).

A fresh source-archive `R CMD check --no-manual` finishes with `Status: OK`
on R 4.6.1 / macOS arm64. All 447 package test expectations pass with no
failures, warnings, or skips. Repository indexes were unavailable during the
check; installed dependencies were sufficient. Independent source review found
no actionable defects. No sanitizers were run; this local validation did not
include hosted CI. This fix remains separate from the already merged
extended-call multiplier correction.

Next step: Include the fix in the next release and record its version here.

## Scalar integer and logical missing values are factored

Status: Resolved in main; merged in [PR #12](https://github.com/jwood000/RcppBigIntAlgos/pull/12) (`0ce8cf0`); not yet released
Priority: High
Evidence: Public API reproduction and failing-before/passing-after regressions

On the review baseline `cb6c36f`, these calls returned `-1` followed by 31
copies of `2`:

```r
RcppBigIntAlgos::primeFactorizeBig(NA_integer_)
RcppBigIntAlgos::primeFactorizeBig(NA)
```

`quadraticSieve()` behaved the same way, while `divisorsBig()` returned the
64 divisors of `-2147483648`. Scalar `NA_real_` and vectors containing missing
values already raised missing-input errors. `convertMpzClass()` in
[GmpConvert.cpp](../../src/GmpConvert.cpp) previously assigned `Rf_asReal(input)`
to an `int` before calling `ISNAN()`, losing the check and introducing an
invalid NaN-to-integer conversion. The fix checks `intInput == NA_INTEGER`
before GMP assignment and removes the unnecessary real conversion.

Three test blocks with 84 expectations in
[testMissingInputs.R](../../tests/testthat/testMissingInputs.R) cover both
scalar missing types across all three functions, existing scalar/vector
missing-value errors, signed integers including both nonmissing integer
boundaries, logical inputs, and zero handling. Against the pre-fix build,
the six scalar integer/logical missing-value expectations fail while the
78 compatibility expectations pass.

The fixed package passes all 447 expectations across 27 test blocks, with no
failures, errors, warnings, or skips. A fresh source-archive
`R CMD check --no-manual` finishes with `Status: OK` using R 4.6.1 on macOS
arm64. Repository indexes were unavailable; installed dependencies were
sufficient. The installed package, native library, NEWS, and generated citation
all report version `1.1.1`. No sanitizers were run; this validation does not
include `--as-cran` or cross-platform testing.

Next step: Include the fix in the next release and record its version here.

## GMP allocations leak during divisor generation

Status: Resolved in main; merged in [PR #16](https://github.com/jwood000/RcppBigIntAlgos/pull/16) (`dc343c5`); not yet released
Priority: High
Evidence: Failing-before/passing-after public API allocation accounting and output regressions

`FactorNum()` in [DivisorsUtils.cpp](../../src/DivisorsUtils.cpp) previously
used `std::unique_ptr<mpz_t[]>`, initialized its elements, and returned without
calling `mpz_clear()` on them. Deleting the array freed its storage, not each
GMP integer's limbs. The `myPow` and negative-branch `myNegative` temporaries
also lacked matching clears.

The fix uses `std::vector<mpz_class>` and `mpz_class` temporaries, releasing
their allocations on normal returns and C++ exception unwinding. Sorting
still merges indices without copying the large integers. Arithmetic, output
order, and raw serialization are unchanged.

The development-only [allocation runner](test-divisor-allocations.R) measures
actual serial `divisorsBig()` calls using delegated GMP allocator callbacks
in a fresh R process. It measures nine inputs at one and 100 calls each:
positive and negative values, many-divisor and exact multiword values, signed
unit controls, and a mixed vector. Returned R values remain alive when the
counter is read. All 18 measurements observe allocations and finish with
zero outstanding GMP blocks and bytes in the fixed build. Baseline `b64e1db`
fails the 14 non-unit measurements; the four unit controls pass. For example,
100 calls to `divisorsBig(1000L)` retain 1,700 blocks / 30,400 bytes before the
fix, versus zero afterward; the negative case retains 1,800 blocks / 31,200
bytes before the fix. These measurements cover normal returns, not injected
exceptions or arbitrary R long jumps. C++ exception cleanup follows from the
automatic ownership and source review.

Seven new expectations in two blocks in
[testDivisorsBig.R](../../tests/testthat/testDivisorsBig.R) check exact signed
prime-power and mixed-prime divisors, odd/even merge sections, repeated vector
elements, and exact names. A fresh source-archive `R CMD check --no-manual`
finishes with `Status: OK`; all 454 expectations across 29 blocks pass without
failures, warnings, or skips. Validation used R 4.6.1 / Apple Clang 17 on macOS
arm64. Repository indexes were unavailable; installed dependencies were
sufficient. Independent review found no actionable defects. No sanitizers
were run, and no CI workflows or package dependencies changed. The allocation
runner is manual development tooling, excluded from the package archive.

The follow-up cleanup uses C++ operators for both merge comparisons,
multiplication, and negation. A fresh isolated installation passes all 454
expectations across 29 blocks again, with no failures, errors, warnings, or
skips. All 18 allocation measurements again observe allocations and finish
with zero outstanding blocks and bytes. This follow-up reran the full test
suite and allocation diagnostics; the package check and benchmark recorded
here were performed before the operator cleanup.

The README workload `2^100 * 3^100 * 5^100` produces 1,030,301 divisors.
Five interleaved baseline/fixed pairs, each in a fresh R process with the same
toolchain and flags, gave median elapsed times of 0.095 s before and 0.111 s
after the fix (about 16 ms / 17% higher). All serialized-output hashes matched.
Input construction, warmup, garbage collection, and output serialization were
outside the timed call; allocation instrumentation was disabled. This records
the cost of the corrected implementation against a baseline that leaked its
temporary GMP allocations.

Next step: Include the fix in the next release and record its version here.

## Empty inputs return an uninitialized integer

Status: Resolved in main; merged in [PR #18](https://github.com/jwood000/RcppBigIntAlgos/pull/18) (`7171778`); not yet released; separate from [issue #9](https://github.com/jwood000/RcppBigIntAlgos/issues/9)
Priority: Medium
Evidence: Source inspection and failing-before/passing-after public-API regressions

When the input had zero elements, both
[PrimeFactorization.cpp](../../src/PrimeFactorization.cpp) and
[Divisors.cpp](../../src/Divisors.cpp) returned a length-one
`cpp11::writable::integers` vector without assigning its element. The cpp11
size constructor allocates integer storage without initializing its contents,
so `primeFactorizeBig()`, `quadraticSieve()`, and `divisorsBig()` could return an
indeterminate value for empty numeric or valid empty `bigz` inputs.

The fix returns an unnamed empty `bigz` vector from both entry points,
identical to `gmp::as.bigz(integer(0))`. Individual nonempty-input results are
`bigz` vectors; multiple inputs return lists of those vectors. In particular,
`primeFactorizeBig(1)` and `quadraticSieve(1)` already returned empty `bigz`
vectors. The shared `CppConvert::MakeEmptyBigz()` helper constructs the
zero-element raw header with class `bigz` and is reused for these existing
positive-one results. `divisorsBig(1)` still returns the `bigz` vector `[1]`.
`namedList` has no effect for empty input, consistent with its documented use
only when the input has more than one element. Raw input headers and
computation options retain their existing validation; nonempty results are
unchanged.

Issue #9 temporarily preserved only the existing type and length. Those
compatibility assertions are replaced with checks of the exact empty result.
The return contract is documented in all three help pages and NEWS.

Four new blocks with 48 expectations in
[testEmptyInputs.R](../../tests/testthat/testEmptyInputs.R) cover empty
numeric, integer, logical, character, `bigz`, and unclassed raw `bigz` inputs
across all three functions; both naming flags where supported; valid
computation options; existing option-validation errors; and the positive-one
factorization results. Exact `expect_identical()` checks against GMP's own
empty vector establish the encoding, class, length, and absence of names.
Against baseline `dc343c5`, all 36 new empty-result expectations fail, while
the ten option-error and two positive-one controls pass. Six updated
empty-result expectations in
[testGmpConvert.R](../../tests/testthat/testGmpConvert.R) require the same
canonical empty `bigz`; the other 237 expectations retain conversion,
malformed-payload, and trailing-byte coverage.

A fresh source-archive `R CMD check --no-manual` finishes with `Status: OK`.
All 496 expectations across 33 blocks pass with no failures, warnings, or
skips, using R 4.6.1 / Apple Clang 17 on macOS arm64. Repository indexes were
unavailable; installed dependencies were sufficient. Independent source and
test review found no correctness defects. No sanitizers were run, and no CI
workflows or dependencies changed. This validation does not include
`--as-cran` or cross-platform checks.

Next step: Include the fix in the next release and record its version here.

## Parallel polynomial scheduling estimates work after completion

Status: Resolved in main; safety fix merged in [PR #20](https://github.com/jwood000/RcppBigIntAlgos/pull/20) (`9cda1b4`), followed by the timing simplification in [PR #21](https://github.com/jwood000/RcppBigIntAlgos/pull/21) (`af1e163`); not yet released
Priority: Medium
Evidence: Source review, guarded native baseline comparison, and serial/parallel public-API checks

`SetThreadsPolys()` in [Polynomial.cpp](../../src/Polynomial.cpp) is called
after merging a batch, before rechecking whether enough relations have been
collected. For `currLim = 2010`, `SaPThresh = 2000`, and `nPolys = 1000`, its
old remaining-work estimate was approximately `-3.65559`. Converting that
value to `std::size_t` is undefined. The original investigation reproduced
this arithmetic with Clang's float-cast-overflow sanitizer; no sanitizers are
used for the current fix. A public-API crash has not been established.

The original safety fix returns no parallel work before evaluating the estimate when
the target is reached or exceeded. It checks floating estimates before
conversion and bounds duration arithmetic before performing it. The original
integer-clock multiplication/division order, tick truncation, and 15/30-second
comparisons are retained. Guards use chrono's actual promoted representation,
which can be unsigned even when the clock itself has a signed representation.
Both duration products and common-period conversions are checked. A positive
elapsed duration whose average truncates to zero ticks still gets the original
full batch; a time limit yielding zero polynomials instead takes the existing
serial fallback.

Boundary regressions specifically protect old valid schedules that a
floating-seconds rewrite changed: three workers with 25 polynomials each at
the 30-second boundary plus 100 nanoseconds; eight workers with one polynomial
each at the one-polynomial limit plus one nanosecond; and an exact 30-second
average with 25 workers where floating-point rounding would force serial
collection. Neighboring tick-crossing cases verify the original transitions.

Both scheduling outputs are cleared on fallback. Zero polynomial counts,
insufficient worker limits, invalid timing measurements, and unrepresentable
estimates also take that path; these are defensive helper boundaries, not
additional public-API failures. The surrounding parallel/serial loops, the
ten-relation threshold increment, and the strict solution-readiness comparison
remain unchanged. Reaching the current target stops further parallel batches
without prematurely declaring solution readiness.

At merge, the development-only [native runner](test-polynomial-scheduling.R) passed all
50 cases with the production helper extracted verbatim. Cases cover target
completion and overshoot, invalid/range-limited estimates, worker limits,
integer timing boundaries, duration overflow guards, common-period conversion,
and nonempty bounded batches. Against baseline `7171778`, an instrumented
comparison fails 21 of 43 cases and passes 22. It replaces
only the old remaining-count declaration with a checked conversion wrapper;
five cases are stopped before an invalid conversion could execute. Other
failures expose stale output values or invalid scheduling decisions under the
fallback contract. Seven synthetic cases run only against the fixed
helper. No original undefined conversion is executed by this comparison, and
it is not a public-API crash reproduction. The runner remains excluded from
the package archive and CI; commands and prerequisites are in
[testing.md](testing.md).

The earlier floating-seconds implementation fails five of these 50 cases:
four integer-clock scheduling regressions and a fine-period conversion guard.
A separate native comparison of extracted helpers matches all 166,048 safe,
nonempty original parallel schedules with positive elapsed time. This includes
55,724 zero-tick averages, nanosecond/millisecond/second clocks, unsigned and
fractional-period clocks, and adjacent timing boundaries. Unsafe, inactive,
and zero-work original schedules are excluded before comparison. This checks
scheduling decisions; it is not an end-to-end performance benchmark.

Four new package expectations in
[testQuadraticSieve.R](../../tests/testthat/testQuadraticSieve.R) check exact
sorted factors and reconstruction of the fixed 162-bit semiprime
`2923003274661805836407421649242809468366377451741` with one and two threads.
Its prime factors are `1208925819614629174706189` and
`2417851639229258349412369`. Baseline statistics confirm MPQS is reached and
the two-thread run enters parallel batches. These output checks pass both
before and after the fix; the native cases establish the boundary regression.

A fresh source-archive `R CMD check --no-manual` finishes with `Status: OK`.
All 500 expectations across 34 blocks pass with no failures, warnings, or
skips, using R 4.6.1 / Apple Clang 17 on macOS arm64. Repository indexes were
unavailable; installed dependencies were sufficient. Independent source and
native-runner review found no actionable defects. No sanitizers were run, and
no CI workflows or package dependencies changed. This validation does not
include `--as-cran` or cross-platform checks.

The merged follow-up timing simplification removes the promoted-representation
and common-period guards above. It converts elapsed time to floating-point seconds,
checks finite positive timing estimates, and compares by division instead of
multiplying a potentially large batch count. The time-limited count is capped
before conversion to `size_t`; fewer than one polynomial still triggers serial
fallback. No epsilon or minimum-one override is introduced.

The progress estimate, worker-selection rule, multiplication/division order,
and 15/30-second budget policy remain the same. Exact integer-clock truncation
is intentionally no longer preserved: boundary rounding can change a batch
size or select serial fallback. The historical equality checks above document
the merged version, not a compatibility requirement for this simplification.
Current diagnostics test safety and the seconds-based policy instead.

The updated development-only runner passes all 52 cases. It covers floating
overflow and underflow, coarse/fine clocks, fractional ticks, large bounded
counts, and clear values on both sides of the one-polynomial limit. A fresh
source-archive `R CMD check --no-manual` finishes with `Status: OK`; all 500
package expectations pass without failures, warnings, or skips. Independent
source review found no actionable defects. No sanitizers, new dependencies,
or CI changes were used. These checks do not establish a performance change.

Next step: Include the merged fixes in the next release and record its version here.

## Oversized solution-search thread counts suppress all sampling attempts

Status: Deferred; behavior unchanged in the current five-optimization batch
Priority: Medium
Evidence: Source inspection and native sampling-boundary coverage; no end-to-end public reproduction

`SolutionSearch()` in [SolutionSearch.cpp](../../src/SolutionSearch.cpp)
rounds the attempt count down to a multiple of `nThreads`:

```text
sampSize = nThreads * (min(myLim, 1000) / nThreads)
```

The division is integer division. If `nThreads > min(myLim, 1000)`, no
dependencies are attempted even when sampleable basis rows exist. Counts above
1,000 always trigger this condition. Public input conversion rejects zero and
negative thread counts but accepts oversized positive counts; the `maxThreads`
argument in the public native entry points is currently unused.
[QuadraticSieve.cpp](../../src/QuadraticSieve.cpp) retains the requested count
across solution-search retries, so further relation collection cannot resolve
the above-1,000 case by increasing nullity. No public nontermination run has
been performed.

The [sampled-basis diagnostic](test-sampled-basis.R) already preserves and
checks the zero-attempt result for nullity 1 with two or eight threads against
the baseline. This establishes existing behavior, not desirable behavior. The
packed rewrite deliberately retains the sampling count, order, and stopping
policy; it does not introduce this issue.

Next step: Define and test a bounded active-worker count so a nonempty attempt
budget cannot round down to zero. Cover counts below, equal to, and above both
the available masks and the 1,000-attempt cap, with serial/parallel factor-result
slot checks. Decide how to handle oversized public requests without changing
ordinary sampling behavior, and validate the fix separately from this batch.

## Rank-zero relation matrices skip valid dependencies

Status: Deferred; behavior unchanged in the current five-optimization batch
Priority: Medium
Evidence: Source inspection and helper-level arithmetic coverage; public reachability unestablished

`SolutionSearch()` in [SolutionSearch.cpp](../../src/SolutionSearch.cpp)
requires `newNrow > 0` before preparing the basis and attempting dependencies.
For a nonempty relation matrix with all-even exponents, the parity matrix has
rank zero, so this guard skips the search. Every single relation is already a
parity dependency in that case, although its square congruence may produce only
trivial factors. The [solution-helper diagnostic](test-solution-search.R)
includes an all-zero exponent fixture that yields a useful factor pair when
passed directly to `GetSolution()`; it does not exercise the outer rank guard.

Normal callers in [QuadraticSieve.cpp](../../src/QuadraticSieve.cpp) collect
relations before invoking solution search, excluding an empty relation set.
They do not explicitly establish positive parity rank. A public input producing
an entirely rank-zero collected matrix has not been demonstrated. The guard
predates the packed rewrite and remains unchanged in this batch.

Next step: Add an actual `SolutionSearch()` regression for nonempty rank-zero
matrices, including useful and trivial square congruences. Define rank-zero
basis preparation and sampling explicitly, retaining the mask-width cap and
checking serial/parallel factor-slot behavior. Treat the empty-matrix calling
contract separately, and validate any change to the current rank/stopping
policy outside this batch.

## Relation storage retains unused polynomials and zero-parity columns

Status: Deferred beyond 1.1.1; implementation preserved on a separate local branch
Priority: Foundational
Evidence: Source inspection; performance gains have not been measured
Checkpoint: `codex/relation-storage-checkpoint` (`5c73853`); see
[SIQS_CHECKPOINT.md](SIQS_CHECKPOINT.md) for preserved work and recovery details.

`GetNPrimes()` and `FactorSerial()` in
[Polynomial.cpp](../../src/Polynomial.cpp) retain one GMP integer for every
attempted polynomial, even if it produces no relation. `GetSolution()` builds
dense exponent columns for polynomial primes and paired cofactors whose
exponents are always even. [SolutionSearch.cpp](../../src/SolutionSearch.cpp)
then discards those zero-parity columns when building the GF(2) matrix.

The pending-partial map consolidation and payload moves are implemented and
validated locally with the other three focused optimizations (packed sampled
basis, conversion views, and skipping the sign exponent without shifting).
These changes do not implement this refactor: per-polynomial GMP storage and
dense even-exponent columns remain. See the native diagnostics and combined
package validation in [testing.md](testing.md).

Proposed representation: retain `X`, a known square multiplier `S`, sign,
and sparse full factor-base exponents, with the invariant:

```text
X^2 == S^2 * (-1)^sign * product(p_i^e_i)  (mod N)
```

For current MPQS, `A = q^2` gives `S = q` for a smooth relation. A pair of
partials sharing cofactor `L` contributes `S = q1*q2*L`. Unmatched partials
still need their residual cofactors. Full exponents remain necessary for
square-root reconstruction; their parities alone suffice for linear algebra.

Next step: Resume and review the preserved refactor independently of SIQS.
Establish fixed-input stage timings and memory measurements while keeping
MPQS operational. Check smooth, negative, and paired
relations, including pairs merged across workers. Verify reconstruction and
multiplicities in serial/parallel modes. No permanent GMP entry should remain
solely because an unsuccessful polynomial was attempted. This is the proposed
SIQS implementation's structural prerequisite; the correctness fixes above
provide a more trustworthy validation baseline rather than dependencies of
the representation itself.

## SIQS polynomial families and incremental roots

Status: Deferred beyond 1.1.1; experimental checkpoint has a known relation-quality regression
Priority: Follow-on to the relation-storage work
Evidence: Experimental implementation and duplicate-relation diagnostics
Checkpoint: `codex/siqs-experiment` (`f3de5d7`), based on the relation-storage
checkpoint; see [SIQS_CHECKPOINT.md](SIQS_CHECKPOINT.md) for validation results
and the unresolved duplicate-relation regression.

[MultiPoly.cpp](../../src/MultiPoly.cpp) currently chooses `A = q^2` and
initializes roots for every polynomial. SIQS can share setup across a family
with squarefree `A`, related `B` values, and incremental root updates.
The achievable speedup needs measurement.

Start with a serial family generator. Choose distinct factor-base primes
whose product `A` is near `sqrt(2*N)/M` for interval `[-M, M]`; construct CRT
components of `B` and `C = (B^2-N)/A`. Enumerate sign choices up to global
sign with Gray-code updates. Keep polynomial roots separate from mutable
segmented-sieve offsets.

For `Q(x) = A*x^2 + 2*B*x + C`, verify:

```text
B^2 == N  (mod A)
(A*x+B)^2 - N == A*Q(x)
```

Each prime in squarefree `A` contributes once to the relation exponents,
including parity. Handle primes dividing `A` explicitly: current root setup
assumes `A` is invertible modulo every factor-base prime. Preserve appropriate
handling for `2`.

Next step: Address duplicate observations and review family selection while
preserving the existing stopping policy. Recheck root updates, emitted relations,
and factor reconstruction, then compare serial and parallel SIQS against MPQS.
Do not increase relation targets merely to compensate for duplicate counts.
Performance on inputs over 100 decimal digits remains unestablished. Keep
double-large-prime cycles, bucket sieving, and replacement linear algebra as
separate studies.

References: [Msieve polynomial generation](https://github.com/radii/msieve/blob/master/mpqs/poly.c)
and [FLINT SIQS interfaces](https://flintlib.org/doc/qsieve/index.html).
