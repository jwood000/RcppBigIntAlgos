# Mapping NEWS releases to source history

This is a working map for reconstructing release notes, based on local history
reachable from `d0384ba` and the dates in [inst/NEWS.Rd](../../inst/NEWS.Rd).
The repository is not shallow. Subsequent maintainer review supplied submission
evidence and confirmed the corrected 1.0.1 release date recorded below.

## How the commits were chosen

Use the current NEWS release date to locate nearby commits on the first-parent
history of `main`. Check each candidate's `DESCRIPTION`, historical NEWS, and
nearby changes. Prefer the last suitable snapshot before the release date,
unless an explicit release-preparation commit gives a better boundary.
Inspect merged changes through the resulting source tree and comparison range.

Dates alone do not establish which sources were submitted. Version numbers can
also lag behind development: changes for the next release sometimes precede
its version bump. Existing tags corroborate four candidates but do not control
this mapping. All selected commits have identical author and committer
timestamps; the dates below use their recorded Eastern offsets.

**Strong** means a useful, well-supported comparison boundary. It does not
establish that the tree exactly matches a CRAN source archive. Maintainer
selections supported by submission emails take precedence over date-only
estimates; submission dates remain distinct from recorded release dates.

## Released versions

| Version | NEWS release date | Candidate commit | Commit date | Evidence |
| --- | --- | --- | --- | --- |
| 0.1.0 | 2018-04-11 | `ea73d38` | 2018-04-11 | Strong: matching version, last commit that day; tag agrees. |
| 0.1.1 | 2018-04-25 | `eda5332` | 2018-04-25 | Strong: matching version and documented Solaris/Windows fixes; last commit that day. |
| 0.1.2 | 2018-04-30 | `9eceb05` | 2018-04-30 | Strong: matching version and Solaris fix; tag agrees. |
| 0.2.2 | 2020-04-19 | `0d25e11` | 2020-04-16 | Strong: matching version and explicit NEWS date; next work is in June; tag agrees. |
| 0.2.4 | 2020-06-23 | `6f8f1e1` | 2020-06-22 | Strong: version bump, NEWS date, and documented cross-reference fix in one commit. |
| 0.3.1 | 2020-09-28 | `dcbb498` | 2020-09-28 | Strong release-intent anchor: version bump and dated NEWS; same-day later work is excluded. |
| 0.3.3 | 2020-10-14 | `a7f0901` | 2020-10-06 | Maintainer-selected: matching version and a reported submission email dated October 6; recorded release date retained separately. |
| 0.3.4 | 2020-11-05 | `f968b20` | 2020-11-03 | Strong: matching version and explicit NEWS date; next work starts 0.3.5. |
| 1.0.0 | 2020-12-15 | `ff482d7` | 2020-12-13 | Strong: matching version and NEWS; final commit before release; tag agrees. |
| 1.0.1 | 2021-01-08 | `5b74218` | 2021-01-08 | Maintainer-confirmed release date and source boundary; version bump and documented fix together. |
| 1.1.0 | 2023-08-16 | `f252d54` | 2023-08-14 | Strong: matching version and last commit before the maintainer-confirmed date; next work is in June 2024. |

The first three versions used the package name `bigIntegerAlgos`.

The maintainer has reviewed and agreed with the candidates for 0.1.1, 0.1.2,
0.2.2, 0.2.4, 0.3.1, 0.3.4, 1.0.0, 1.0.1, and 1.1.0, and selected
`a7f0901` for 0.3.3 using submission history. Retain `ea73d38` as the initial
0.1.0 baseline: the alternative `fef0903` already includes changes documented
under 0.1.1.

## Reviewed development checkpoints

These checkpoints preserve useful intermediate boundaries for versions later
marked never released. They supplement the public-release comparison ranges.

| Version | Checkpoint | Commit date | Evidence |
| --- | --- | --- | --- |
| 0.2.3 | `d805622` | 2020-06-21 | Agreed with the maintainer: final 0.2.3 snapshot before the documentation fixes and 0.2.4 bump. |
| 0.3.0 | `6ba5d9d` | 2020-09-28 | Proposed by the maintainer and checked: DESCRIPTION says 0.3.0, and this commit adds its NEWS entry for multithreading and gmpxx. |
| 0.3.2 | `b99dbbf` | 2020-09-29 | Selected by the maintainer, who reports a September 29 submission email; DESCRIPTION says 0.3.2 and NEWS records the same date. |

The R and C++ sources at `6ba5d9d` match the agreed 0.3.1 boundary
`dcbb498`. The intervening commits add tests, update README, and change the
version and NEWS. The 0.3.1 bump marks 0.3.0 as never released.

After reviewing submission emails, the maintainer reported that the 0.3.0
submission appears to have had invalid URLs. This is consistent with the
README URL correction in `701b196` and the subsequent 0.3.1 NEWS entry.
Retain 0.3.0 as a submission/development checkpoint, with its algorithm changes
accounted for in the public 0.3.1 release. This email evidence is reported by
the maintainer; the emails themselves were not inspected during this audit.

For 0.3.2, `b99dbbf` was committed at 05:55 on September 29, 2020. It includes
the preceding matrix-reduction memory fix and subsequent matrix-reduction
changes. The maintainer's submission email supports using this snapshot as
the 0.3.2 submission checkpoint; its exact source contents have not been
compared with the submitted archive. Review `dcbb498..b99dbbf` for this stage.
Commit `9fd3480` later marks 0.3.2 as never released while introducing 0.3.3,
so retain the distinction between submission history and public releases.

## Boundary details and date discrepancies

- **0.1.0 and 0.1.1:** NEWS at the candidate commits still says April 12 and
  April 28. Commit `e19dee6` on April 30 corrects these to April 11 and April 25.
  Use the corrected dates now recorded in `inst/NEWS.Rd`.
- **0.3.1:** The selected commit is the explicit release bump at 08:51 on
  September 28. The last commit that day already reports version 0.3.2.
  Even filtering for version 0.3.1 selects the later memory fix `e98c920`;
  the next commit, `ef0ce2b`, records that fix under 0.3.2. This is why the
  morning release-preparation commit is a better comparison boundary.
- **0.3.3:** The maintainer selected `a7f0901` and reported a submission email
  dated October 6, 2020, matching the commit date. This replaces the original
  date-only estimate `729cd82`. Commit `9fd3480` introduced NEWS with an
  October 4 date; `29bd237` later changed it to October 14 when preparing
  0.3.4. Retain the recorded October 14 release date separately: an October 6
  submission does not establish the publication date. With the selected
  source boundary, the October 12 and 14 changes in `a7f0901..729cd82`,
  including `9c770ab`, enter the comparison toward 0.3.4. Use
  `a7f0901..f968b20` for that next release comparison.
- **1.0.1:** Commit `5b74218` is from January 8, 2021, and bumps the version
  to 1.0.1 while fixing `showStats`. Its historical NEWS entry incorrectly
  says January 9, 2020. The maintainer confirmed the public release date as
  **January 8, 2021**, and `inst/NEWS.Rd` has been corrected accordingly.
- **1.1.0:** The maintainer confirmed August 16, 2023. NEWS in the candidate
  still says `TBD`, so the source NEWS alone cannot verify that date.

## Comparison scope and consolidated development history

The rewritten NEWS follows the agreed source checkpoints, including the
selected 0.2.3, 0.3.0, and 0.3.2 development/submission snapshots. Each entry
describes the diff from the preceding selected checkpoint. Public releases
0.2.4, 0.3.1, and 0.3.3 explicitly carry forward their preceding development
entries, so the public-release story remains complete.

Four other unreleased milestones have been consolidated: 0.2.0 and 0.2.1
into 0.2.2, 0.2.5 into 0.3.0, and 0.3.5 into 1.0.0. Their original historical
NEWS remains available at `f252d54:NEWS`. The origins are also identified in
the new version introductions. The table below records how that work reaches
the next public release; a version bump alone is not evidence of publication.

| Development headings within the interval | Next released version | Comparison range |
| --- | --- | --- |
| 0.2.0, 0.2.1 | 0.2.2 | `9eceb05..0d25e11` |
| 0.2.3 | 0.2.4 | `0d25e11..6f8f1e1` |
| 0.2.5, 0.3.0 | 0.3.1 | `6f8f1e1..dcbb498` |
| 0.3.2 | 0.3.3 | `dcbb498..a7f0901` |
| 0.3.5 | 1.0.0 | `f968b20..ff482d7` |

For example, inspect the source and commit messages for 0.2.2 with:

```sh
git log --reverse --oneline 9eceb05..0d25e11
git diff --stat 9eceb05..0d25e11
git diff 9eceb05..0d25e11 -- DESCRIPTION NAMESPACE R src inst/include man
```

When a selected submission checkpoint falls within a public-release interval,
split the interval there as recorded in the audit table below. Read actual
diffs before adding NEWS claims: a commit message or a large diff alone does
not establish a behavioral or performance change.

One verified example of why the dates matter is `8cb899e` (December 19, 2020),
which increases the elliptic-curve threshold after the 1.0.0 release date.
It belongs in the comparison toward 1.0.1 even though DESCRIPTION still says
1.0.0 at that commit.

## Completed NEWS reconstruction audit

All agreed intervals have been inspected through their final source diffs,
commit histories, R wrappers, and relevant documentation. NEWS now has fifteen
version sections, including the upcoming 1.1.1 entry. Both formats use the
same text, grouped by features, fixes, interface changes, improvements,
performance, and other changes where applicable.

| Version | Baseline or exact comparison | Supporting evidence and resulting entry |
| --- | --- | --- |
| 0.1.0 | `ea73d38` | NAMESPACE, R wrappers, and man pages establish the initial `bigIntegerAlgos` name and the two exported factoring/divisor functions. |
| 0.1.1 | `ea73d38..eda5332` | `9c4ca21`, `24aa970`, `374d4a8`: Solaris numeric-call fix, adjusted sieve thresholds, and Windows-only C++11 settings. |
| 0.1.2 | `eda5332..9eceb05` | `3c5c818`: replaces ambiguous `std::pow`/`std::exp` calls; historical NEWS identifies Solaris. |
| 0.2.2 | `9eceb05..0d25e11` | `4b29156`, `d0644a5`, `a320ee7`, `8e95045`: rename, statistics, interrupts, and QS factoring for divisor generation. `e887b0e` fixes prime-cofactor multiplicities; `cb88036`, `bf39fdc` add partial relations and compact storage. Final conversion code, build metadata, and tests support the input, dependency, and storage changes. |
| 0.2.3 | `0d25e11..d805622` | `a1d65fb`, `c43912e`, `db8e28b`, `4d3089e`: evaluate only sieve candidates, calculate starting positions directly, retune thresholds, and expand semiprime tests. |
| 0.2.4 | `d805622..6f8f1e1` | Corrects both help links from `\link[gmp]{factorize}` to `\link[gmp:factor]{factorize}`; no runtime source changes. |
| 0.3.0 | `6f8f1e1..6ba5d9d` | Final R wrappers/NAMESPACE expose `nThreads`, `skipExtPolRho`, and `stdThreadMax`. `bceafad`, `70be17b` establish segmentation and smaller matrices; `70422d6`, `c7b6166` add stage timings; `08d991b`, `f09d2d3`, `9fce6e3` migrate to GMP's C++ interface. |
| 0.3.1 | `6ba5d9d..dcbb498` | `701b196` fixes the README URL; `849d443` adds parallel and argument-validation tests. Runtime source is unchanged. |
| 0.3.2 | `dcbb498..b99dbbf` | `e98c920` guards access to a second matrix row; `5472aeb`, `330ad95` add matrix dimensions and clarify timings. |
| 0.3.3 | `b99dbbf..a7f0901` | `1d4b6e4` rewrites matrix reduction with bitsets; `ddfa820` addresses further sanitizer findings; `4545c69`, `8cd59d8` remove speculative storage reservations and retune sieving. |
| 0.3.4 | `a7f0901..f968b20` | `dccc2cb` narrows logarithm storage; final MultiPoly/SieveUtils code specializes marking and sizes segments; `9c770ab` adds integer modular inversion; `8fab919` documents interruption latency. |
| 1.0.0 | `f968b20..ff482d7` | `5b6050f`, `3564a4a` introduce general factorization, parallel ECM, divisor controls, and the simplified quadraticSieve interface. `6a3b01e`, `f50cc3b`, `d5fbe22`, `07cb888`, `eae6561` improve divisibility checks and sieve-index locality. |
| 1.0.1 | `ff482d7..5b74218` | `5b74218` corrects statistics completion/formatting; `8cb899e` increases the ECM budget. |
| 1.1.0 | `5b74218..f252d54` | `d9506df`, `7ebf9f4` migrate to cpp11/standard threads/system GMP and C++14. Final conversion code applies the double-precision bound to negative inputs; DESCRIPTION moves gmp to Imports; workflows replace Travis. |
| 1.1.1 | `f252d54..HEAD` plus current citation/version work | `cf86b7c` preserves the extended-rho power multiplier; `44c130a` expands CI and installs macOS GMP dependencies. Current CITATION and native-version check are recorded as upcoming changes. |

Attribution decisions retained from the audit:

- Performance entries describe concrete storage or algorithm changes without
  claiming numerical speedups from historical README timings.
- RcppThread is introduced as a dependency in 0.2.2; public parallel controls
  arrive in 0.3.0, whose default is still one thread.
- The 0.3.2 entry describes its specific matrix guard, without claiming that
  all memory issues were resolved. Further fixes belong to 0.3.3.
- Move-iterator repairs in `ddfa820` restore behavior already present at
  `b99dbbf`, so they are not a new improvement relative to that boundary.
- The 0.3.4 source remains MPQS. File organization and commit messages about
  preparation for SIQS are not described as an SIQS implementation.
- The `nThreads = 1` debugging assignment removed by `0415d17` was introduced
  within the same 1.1.0 development interval. It is not a released regression.
- The shared 1.0.0 wrapper accepts vector input to `quadraticSieve()`, but its
  documented contract still describes a scalar input. NEWS advertises the
  explicitly documented vectorized `primeFactorizeBig()` API instead.
