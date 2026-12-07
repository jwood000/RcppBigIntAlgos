# Deferred work and regression anchors

Updated December 7, 2026. This is the remaining backlog and the minimum evidence
needed to resume it. Build commands and retained native checks are in
[testing.md](testing.md). Merge status below comes from the recorded reviews;
release inclusion must be checked against NEWS.

## Open: relation storage

Deferred beyond 1.1.1. The independent refactor is preserved locally on
`codex/relation-storage-checkpoint` at
`5c738534c9d26e4bec849732c6576a55374f1d36`.

Current MPQS retains a GMP prime for every attempted polynomial, including
unsuccessful ones, and builds dense exponent columns that are always even.
Pending-partial consolidation and interval views reduce copies but do not
remove this storage. Performance gains from the larger refactor are unmeasured.

Retain `X`, a known square multiplier `S`, sign, and sparse full factor-base
exponents, satisfying:

```text
X^2 == S^2 * (-1)^sign * product(p_i^e_i)  (mod N)
```

For MPQS, `A = q^2` gives `S = q`; paired partials with shared cofactor `L`
give `S = q1*q2*L`. Full exponents are needed for reconstruction; only their
parities belong in linear algebra. Unmatched partials still need their cofactor.

Resume this refactor separately from SIQS. Check negative, smooth, and paired
relations, including cross-worker pairs, reconstruction, and multiplicities.
No permanent GMP entry should exist solely for an unsuccessful polynomial.
Measure stage time and memory against a fixed MPQS input set before claiming
an improvement.

## Open: SIQS duplicate relations

Deferred beyond 1.1.1. The experiment is preserved locally on
`codex/siqs-experiment` at `f3de5d720c550410aa70a702e9f98396bd057b1f`.
It depends on the relation-storage checkpoint and adds polynomial families,
incremental roots, family scheduling, and full-width dependency sampling.
Neither checkpoint branch had been pushed when preserved.

The experiment passed its package and mathematical checks, but relation
quality regressed. Keep these two investigation inputs:

- RSA79: `7293469445285646172092483905177589838606665884410340391954917800303813280275279`.
  The first matrix had 12,747 relations, rank 12,538, and 209 valid basis
  dependencies, all yielding trivial splits. There were 208 duplicate canonical
  square congruences; all 202 zero-parity rows normalized to `+1` or `-1`.
- 59-digit fixture: `40163516625551770258103167344195697445249251238868897782639`.
  Repeated observations with identical absolute `X` produced 99 partial pairs.
  Those trivial rows and two redundant smooth rows accounted for the entire
  101-dimensional kernel. Distinct `A` values did not prevent duplicates.

An observed eight-thread RSA79 run took 91.079 seconds with SIQS versus the
user's 77.657-second MPQS run: faster collection was outweighed by unsuccessful
matrix solves. This was not a controlled performance benchmark. A bounded
101-digit diagnostic checked roots/families, not completed factorization or
useful relation yield; performance above 100 digits remains unestablished.

Address duplicate observations and overlapping family selection while keeping
the stopping policy. Do not raise relation targets to mask duplicate counts,
and do not discard all zero-parity rows: some yield proper factors. Full-width
sampling solves a separate word-size limitation and does not fix duplicates.

For a resumed serial family generator, use squarefree `A` near `sqrt(2*N)/M`,
CRT components of `B`, and Gray-code updates up to global sign. Keep roots
separate from mutable segment offsets and verify:

```text
B^2 == N  (mod A)
(A*x+B)^2 - N == A*Q(x)
```

Primes dividing `A` contribute once to relation exponents and require explicit
root handling; retain special handling for 2. Verify relations and factors
before parallel family scheduling. Double-large-prime cycles, bucket sieving,
and replacement linear algebra remain separate studies.

### Recovery

The focused release baseline is `af1e163de492521006b7ae702610bd41d8597789`.
Use `git worktree list` to locate the existing experiment checkout; the
relation-only checkpoint can be resumed independently. The local backup is:

```text
~/.codex/checkpoints/RcppBigIntAlgos/2026-12-05-release-1.1.1-119zf7qk/
```

`RESTORED.txt` identifies the commits, stash, and saved checkout.
`release-and-checkpoints.bundle` preserves complete Git history for the release,
both checkpoints, and the restoration stash. The directory also contains
source archives, staged/unstaged patches, file hashes, and temporary audit
material. These recovery details replace the separate SIQS checkpoint note.

## Fixed on the current optimization branch

These require merge/release tracking, not another redesign. Native reproduction
commands and the current validation summary are in [testing.md](testing.md).

- **ECM overflow:** squaring the seed now happens in GMP. At seed 75,024,
  correct `u = s*s - 5` is 5,628,600,571; 32-bit native arithmetic produced
  1,333,633,275. Seed 65,536 happens to wrap to the correct final value;
  the first mismatch is 65,537. Forced-width diagnostics are not a native
  Windows build; confirm the hosted Windows package check before release.
- **Solution-search worker counts:** cap workers to the available attempts;
  native zero requests use one worker. Previously requests above the attempt
  budget, including all requests above 1,000, attempted no dependencies.
  Public validation still rejects zero. No public nontermination reproduction
  was established.
- **Rank-zero/empty relations:** all-even nonempty matrices now reach dependency
  search; empty relation sets return before stride-dependent rank calculations.
  Useful and trivial rank-zero cases are native regressions; public reachability
  of an entirely rank-zero collected matrix remains unestablished.

## Resolved correctness work

These merged fixes have retained regressions. Their full investigation logs
are in Git history; repeat them only when a related change needs validation.

| Fix | Merge record | Crucial regression evidence |
| --- | --- | --- |
| Perfect-power multiplicities | [PR #5](https://github.com/jwood000/RcppBigIntAlgos/pull/5), `d0384ba` | [testPrimeFactorizeBig.R](../../tests/testthat/testPrimeFactorizeBig.R): powers 1/2/3/6 and exact reconstruction |
| `divisorsBig(-1)` crash | [PR #8](https://github.com/jwood000/RcppBigIntAlgos/pull/8), `f1d3a56` | [testDivisorsBig.R](../../tests/testthat/testDivisorsBig.R): signed units and input representations |
| Malformed/padded bigz payloads | [PR #10](https://github.com/jwood000/RcppBigIntAlgos/pull/10), `cb6c36f` | [testGmpConvert.R](../../tests/testthat/testGmpConvert.R): metadata bounds, encoded strides, sign-zero compatibility |
| Scalar integer/logical missing values | [PR #12](https://github.com/jwood000/RcppBigIntAlgos/pull/12), `0ce8cf0` | [testMissingInputs.R](../../tests/testthat/testMissingInputs.R): reject missing values before conversion |
| Lost unfinished rho cofactors | [PR #14](https://github.com/jwood000/RcppBigIntAlgos/pull/14), `b64e1db` | Native `n=12`, limit 1: factor 3, residual 4; `n=8112`, limit 2: residual 169. No public reproducer established. |
| GMP divisor-allocation leaks | [PR #16](https://github.com/jwood000/RcppBigIntAlgos/pull/16), `dc343c5` | Delegated allocator accounting: 100 calls on 1000 retained 1,700 blocks/30,400 bytes before, zero after; output regressions remain in testDivisorsBig.R. |
| Uninitialized empty results | [PR #18](https://github.com/jwood000/RcppBigIntAlgos/pull/18), `7171778` | [testEmptyInputs.R](../../tests/testthat/testEmptyInputs.R): exact canonical empty bigz and option validation |
| Unsafe polynomial scheduling | [PR #20](https://github.com/jwood000/RcppBigIntAlgos/pull/20), `9cda1b4`; [PR #21](https://github.com/jwood000/RcppBigIntAlgos/pull/21), `af1e163` | Native target/estimate/timing guards; [testQuadraticSieve.R](../../tests/testthat/testQuadraticSieve.R) exercises serial and parallel MPQS. Current policy uses floating seconds; historical integer-tick equality is not required. |

Allocation measurements covered normal returns, not arbitrary R long jumps.
The original scheduling defect was established at helper level, not by a public
crash. Current local validation does not replace hosted cross-platform checks.
