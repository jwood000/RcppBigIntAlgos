# Development review guide

Start here, review the relevant production diff, then run the matching check in
[testing.md](testing.md). This directory is excluded from package archives and CI.
Public behavior is covered by [tests/testthat](../../tests/testthat).

## Key findings

| Area | Conclusion to retain |
| --- | --- |
| MPQS roots | `A*Q(x) = (A*x+B)^2-N`; the polynomial prime exceeds the factor base, so `A` is invertible. Root membership replaces a GMP remainder. Existing segment-offset behavior is preserved. |
| Relations | Pending factors and intervals share one map entry; unmatched worker nodes transfer without copying. The interval view borrows complete vectors, whose sizes match relation counts. |
| Dependencies | Each relation stores 64 basis bits. Empty, rank-zero, and oversized-thread cases are handled. Reduction buffers are released before reconstruction. |
| Reconstruction | Powers stay exact through exponent two; larger powers use modular arithmetic beyond four times the modulus bit length. Residues and returned factors agree with the exact oracle. The cutoff has synthetic support, not an end-to-end speed guarantee. |
| ECM | One odd-only generator supplies primes through the stage-bound sentinel: 4,795 primes and 23,191 sieve bytes at the largest setting. Seed squaring occurs in GMP to avoid Windows' 32-bit `unsigned long` overflow. |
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
