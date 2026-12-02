# Development notes and checks

This directory keeps implementation notes, reproducible checks, and evidence
behind development decisions for RcppBigIntAlgos. It is excluded from R package
distributions by the existing `^\.github$` rule in
[.Rbuildignore](../../.Rbuildignore).

| Start here | Purpose |
| --- | --- |
| [testing.md](testing.md) | Build an isolated package, run focused or complete tests, and validate factorization regressions |
| [releases.md](releases.md) | Keep package metadata and NEWS consistent, and reconstruct release history from verified commits |
| [news-history.md](news-history.md) | Trace NEWS entries to reviewed commit diffs and submission history |
| [DEFERRED_ISSUES.md](DEFERRED_ISSUES.md) | Reviewed findings, their evidence and disposition, and the proposed groundwork for SIQS |

Public regression tests belong in [tests/testthat](../../tests/testthat).
Future native reproductions, benchmark scripts, or instrumentation can live
here alongside the notes explaining how to run them.

## Implementation map

| Area | Main sources |
| --- | --- |
| R entry points and native wrappers | [IntegerFactorization.R](../../R/IntegerFactorization.R), [PrimeFactorization.cpp](../../src/PrimeFactorization.cpp), [Divisors.cpp](../../src/Divisors.cpp) |
| Factorization dispatch, perfect powers, and constrained Pollard rho | [PrimeFactorUtils.cpp](../../src/PrimeFactorUtils.cpp) |
| Small-number factoring and elliptic curves | [PollardRho.cpp](../../src/PollardRho.cpp), [LenstraECM.cpp](../../src/LenstraECM.cpp) |
| MPQS parameters and factor base | [QuadraticSieve.cpp](../../src/QuadraticSieve.cpp), [SieveUtils.cpp](../../src/SieveUtils.cpp), [TonelliShanks.cpp](../../src/TonelliShanks.cpp) |
| Polynomial generation, segmented sieving, and relation collection | [MultiPoly.cpp](../../src/MultiPoly.cpp), [Polynomial.cpp](../../src/Polynomial.cpp) |
| GF(2) reduction and factor extraction | [ReduceMatrix.cpp](../../src/ReduceMatrix.cpp), [SolutionSearch.cpp](../../src/SolutionSearch.cpp) |
| GMP conversion and divisor generation | [GmpConvert.cpp](../../src/GmpConvert.cpp), [DivisorsUtils.cpp](../../src/DivisorsUtils.cpp) |

Headers are in [inst/include](../../inst/include). The package uses `cpp11`
for its R interface and GMP for arbitrary-precision arithmetic.

## Current direction

The December 2026 review starts with correctness and resource ownership. The
perfect-power multiplier fix and its regression coverage were merged in
[PR #5](https://github.com/jwood000/RcppBigIntAlgos/pull/5). The backlog records
the validation evidence and distinguishes this merged fix from the open findings.

The next algorithmic work is to measure the existing MPQS stages and simplify
relation storage. That representation change prepares the collector and solver
for the Self-Initializing Multiple Polynomial Quadratic Sieve (SIQS). A serial
SIQS implementation and its mathematical checks should establish the baseline
before parallel polynomial-family scheduling is introduced. The proposed
sequence and scope are recorded in [DEFERRED_ISSUES.md](DEFERRED_ISSUES.md).

## Keeping useful development records

For an investigation, retain the question, source revision and relevant local
changes, reproduction method, observed result, conclusion, and limitations.
Distinguish a public R reproduction, a native helper check, source inspection,
and a performance hypothesis. A local passing test run establishes only the
recorded source and environment; record merge or release status separately.

Add GitHub issue and pull-request links when available, and update an existing
entry as its disposition changes. The backlog records technical evidence and
follow-up work; it does not imply that every item has been filed on GitHub.

Keep disposable builds outside the checkout. Retain benchmark inputs,
environment, source identity, and final measurements when they support a
decision. Prefer extending the relevant note to keeping parallel summaries
of the same investigation.
