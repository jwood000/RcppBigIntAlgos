# SIQS experiment checkpoint — December 5, 2026

This experiment and the relation-storage refactor are excluded from 1.1.1.
This is a development checkpoint, not a release candidate.

## Preserved work

- Focused 1.1.1 fixes: `af1e163de492521006b7ae702610bd41d8597789`,
  including the merged floating-point scheduling simplification (PR #21).
- Relation storage alone: `codex/relation-storage-checkpoint`, commit
  `5c738534c9d26e4bec849732c6576a55374f1d36`.
- SIQS experiment: `codex/siqs-experiment`, commit
  `f3de5d720c550410aa70a702e9f98396bd057b1f`, based on that relation-storage
  checkpoint. Its additional changes include polynomial families, incremental
  roots, family scheduling, and full-width dependency sampling.

These are local checkpoints; neither checkpoint branch has been pushed.
The relation checkpoint can be resumed independently. The SIQS checkpoint
includes and depends on the relation-storage refactor; it is not an independent
patch against the 1.1.1 release baseline.

## Validation and unresolved regression

Before checkpointing, the experiment passed 508 package expectations,
`R CMD check --no-manual`, and the development-only scheduling, relation,
and SIQS native diagnostics. No sanitizers were run and no CI dependencies
were added. These checks did not establish acceptable relation quality or
large-input performance.

For the RSA79 input
`7293469445285646172092483905177589838606665884410340391954917800303813280275279`,
the completed eight-thread SIQS run took 91.079 seconds versus the user's
77.657-second MPQS run. The SIQS collection stage was faster, but repeated
unsuccessful matrix solves made total runtime worse. These timings are
observations, not a controlled cross-machine performance guarantee.

A subsequent first-matrix audit found 12,747 relations, rank 12,538, and
209 independent dependencies. All 209 basis dependencies were valid but
produced trivial splits. There were 208 duplicate canonical square
congruences. The 202 zero-parity rows all normalized to `+1` or `-1` modulo
the input and were individually trivial.

An independent 59-digit fixture,
`40163516625551770258103167344195697445249251238868897782639`, confirmed
the origin: 99 pairs of partial relations combined repeated observations
with identical absolute `X`.
Those 99 trivial zero-parity rows plus two redundant smooth rows accounted
for its entire 101-dimensional kernel. The new family selector generates
heavily overlapping prime sets; distinct `A` values do not prevent repeated
observations.

The next investigation should address duplicate observations and family
selection while preserving the existing stopping policy. Do not increase
the relation target merely to compensate for duplicate counts. Do not discard
all zero-parity rows indiscriminately: some can yield a proper factor.

The full-width dependency sampler fixes a separate machine-word limitation.
It does not resolve the duplicate-relation regression and has not been
ported into the focused 1.1.1 checkout.

The bounded 101-digit diagnostic validated family/root behavior, not a
completed factorization or useful relation yield. Performance on inputs over
100 decimal digits remains unestablished.

## Resuming

Use `git worktree list` to locate the existing SIQS checkout. Use the
relation-only branch for the smaller refactor and the SIQS branch for the
dependent experiment. Keep native diagnostics development-only.

The release restoration also preserves source archives, exact staged and
unstaged patches, file hashes, Git history, and temporary audit evidence
outside the repository in the maintainer's local backup directory:
`~/.codex/checkpoints/RcppBigIntAlgos/2026-12-05-release-1.1.1-119zf7qk/`.
Its `RESTORED.txt` receipt identifies the commits, stash, and saved checkout.
The verified `release-and-checkpoints.bundle` contains complete Git history
for the focused release, both checkpoint branches, and the restoration stash.
The original relation-storage stash is retained, together with a new stash of the original checkout immediately before restoring `main`.
