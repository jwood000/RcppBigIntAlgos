# Development review guide

Start here, review the relevant production diff, then run the matching check in
[testing.md](testing.md). This directory is excluded from package archives and CI.
Public behavior is covered by [tests/testthat](../../tests/testthat).

## Key findings

| Area | Conclusion to retain |
| --- | --- |
| MPQS roots | `A*Q(x) = (A*x+B)^2-N`; the polynomial prime exceeds the factor base, so `A` is invertible. Root membership replaces a GMP remainder. Existing segment-offset behavior is preserved. |
| Candidate scan | A maximum reduction skips 128-entry blocks with no values above the cutoff. Promising blocks retain the strict comparison and ascending candidate order, including partial final blocks. |
| Segment sizing | Keep the existing default: doubled/tripled segments passed correctness checks but showed inconsistent full eight-thread RSA79 gains. Future tuning must preserve the original interval rounding and polynomial sequence. |
| Relations | Pending factors and intervals share one map entry; unmatched worker nodes transfer without copying. The interval view borrows complete vectors, whose sizes match relation counts. |
| Dependencies | Deterministic unit free-coordinate assignments and back-substitution construct the full basis. Each relation stores `ceiling(nullity / 64)` packed words; selection masks span every basis vector. Randomness is confined to choosing combinations afterward. Empty, rank-zero, and worker boundaries remain covered. |
| Reconstruction | Accept a proper divisor and derive its complement by exact division; the two gcds need not be complementary. Large powers use modular arithmetic beyond four times the modulus bit length. The cutoff has synthetic support, not an end-to-end speed guarantee. |
| ECM | One odd-only generator supplies the required stage primes. Seed squaring uses GMP; scheduling bounds requests before arithmetic. Pending cofactors carry their nested perfect-power multiplicities into QS. |
| Factorization and divisors | A prime residual bypasses bounded rho. Divisor counts and encoded sizes are checked against index, header, and output limits before unsafe arithmetic or allocation. |
| Conversion | Public regressions preserve vector inputs and validation order and reject nonfinite/oversized scalar thread counts. Native conversion duplicates were retired. |

Full relation-storage redesign and SIQS remain deferred. Their checkpoint
commits, unresolved duplicate-relation evidence, and recovery instructions are
in [DEFERRED_ISSUES.md](DEFERRED_ISSUES.md). Historical release maintenance belongs
in [releases.md](releases.md) and [news-history.md](news-history.md).

## Keep future reviews small

- Keep one current summary per topic. Replace obsolete findings instead of
  appending chronological validation reports.
- Prefer public regressions. Keep a native check only for a specific invariant,
  boundary, or resource issue the public API cannot exercise reliably.
- Extend the relevant runner; remove superseded variants, old-source adapters,
  snapshot serializers, and one-off benchmark machinery when a decision settles.
- Keep raw logs, build products, and experimental traces outside the checkout.
  Record the decisive result and its limitations here; Git retains prior tracked versions.
- Preserve exact repro inputs and recovery details for unresolved work. A passing
  local run does not establish Windows behavior or large-input performance.
