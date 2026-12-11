# RcppBigIntAlgos 1.1.2

## Bug Fixes

* Fixed compilation failures on Linux with Clang 23 by explicitly including `<functional>` wherever `std::ref`, `std::cref`, or `std::greater` is used ([PR #32](https://github.com/jwood000/RcppBigIntAlgos/pull/32)).

## Other

* Added Linux CI checks with R-devel, Clang 23, and libc++ to catch missing standard-library headers.

# RcppBigIntAlgos 1.1.1

## Bug Fixes

* Fixed ECM curve-parameter overflow on platforms with 32-bit `unsigned long`, including Windows, by squaring the curve seed in GMP.
* Fixed scalar thread-count validation performing an out-of-range floating-to-integer conversion before rejecting infinite or excessively large inputs.
* Fixed quadratic-sieve solution search skipping all attempts when the requested thread count exceeds the attempt budget, and skipping valid dependencies in rank-zero relation matrices. Empty relation sets now return safely.

* Fixed quadratic-sieve reconstruction returning noncomplementary or trivial factors when a relation shares a factor with the input. A proper divisor now determines its exact complementary factor.
* Fixed divisor-count and encoded-output size overflow in `divisorsBig()`. Results beyond the representation limits now produce an error before unsafe allocation or arithmetic.
* Fixed parallel ECM continuing to schedule curves after finding a factor, allowing the final worker to exceed its stage boundary, and overflowing worker-count calculations for oversized requests.
* Fixed lost prime-factor multiplicities after perfect-power reduction in extended Pollard rho and recursive ECM-to-QS fallback, which could produce incomplete factorizations in `primeFactorizeBig()` and missing divisors in `divisorsBig()`.
* Fixed a crash when `divisorsBig()` receives `-1`, either alone or in a vector. The divisors of `-1` are now correctly returned as `-1` and `1`.
* Added bounds and metadata checks when reading raw `bigz` inputs, so malformed headers, signs, and truncated payloads produce errors before unsafe reads or allocations. Corrected decoding of vectors containing leading zero magnitude words.
* Fixed scalar integer and logical `NA` inputs being factored as integers. `primeFactorizeBig()`, `quadraticSieve()`, and `divisorsBig()` now reject them with the existing missing-input error.
* Fixed constrained Pollard rho discarding unfinished cofactors when a recursive call exhausts its iteration budget. These cofactors are now retained for later factorization stages.
* Fixed GMP allocation leaks during divisor generation by automatically releasing the divisor storage and temporary large integers used by `divisorsBig()`.
* Fixed empty inputs returning an uninitialized integer. `primeFactorizeBig()`, `quadraticSieve()`, and `divisorsBig()` now return an unnamed empty vector of class `bigz` for empty inputs.
* Fixed invalid work estimates after parallel polynomial batches reach or exceed the relation target. When more relations are needed, invalid or empty batch estimates now trigger the existing serial fallback.

## Improvements

* Scan MPQS log buffers in blocks of 128 entries, skipping blocks whose maximum does not exceed the existing cutoff while preserving candidate order.
* Test the residual after trial division for primality before attempting bounded Pollard rho.
* Use modular exponentiation for large accumulated powers during quadratic-sieve reconstruction, retaining exact powers for small intermediates.
* Removed a redundant large-integer remainder from each prime's MPQS sieve-root setup by reusing the computed roots.
* Release the elimination matrix and column permutation before dependency reconstruction, and read smooth and partial intervals directly without copying their large integers.
* Generate the ECM prime table with one bound-based, odd-only sieve, including the required lookahead prime and preserving stage exponents and curve scheduling. Removed the unused prime-count generator and its helpers.

* Construct the full quadratic-sieve nullspace basis deterministically in packed 64-bit words, using additional words when nullity exceeds 64. Dependency selection can use every basis vector; search order is unchanged for nullities up to 64.
* Combined pending partial-relation factors and intervals in one map, moved completed relation payloads into their final storage, and transferred unmatched map nodes directly between workers and the master.
* Removed temporary numeric and integer vector copies during input conversion while retaining validation and input values.
* Avoided shifting the exponent vector when skipping the sign column during quadratic-sieve square-root reconstruction.
* Reduced quadratic-sieve dependency-search work by reading packed selection masks directly and computing sampling limits with native arithmetic.
* Reuse temporary index-vector storage during matrix elimination and nullspace back-substitution.
* Avoided redundant modular exponentiation in Tonelli–Shanks by reusing successive squares and an already-computed power.
* Reduced MPQS sieve-root setup work by using 64-bit modular arithmetic after reducing the large polynomial coefficients.
* Reduced Pollard rho iteration work by using absolute differences in batched GCD products.
* Skipped zero-exponent terms during quadratic-sieve square-root reconstruction.
* Reduced temporary GMP allocations in ECM point addition by reusing existing scratch integers.
* Avoided repeated exponentiation during divisor generation by building consecutive prime powers incrementally.
* Use GMP exact division where trial division, Pollard rho, and directly tested quadratic-sieve candidates have already established divisibility.
* Avoided redundant exponentiation during perfect-power reduction by using GMP's exact-root result, preserving reduced bases and multiplicities.
* Reduced quadratic-sieve dependency-search work by skipping unselected basis rows and accumulating factor exponents in matrix row order, preserving sampled dependencies and reconstruction.
* Reduced ECM scalar-traversal overhead by reading bits directly while preserving curve calculations and search order.
* Reduced Tonelli–Shanks polynomial setup work by using GMP's Legendre symbol for the nonresidue search, preserving the selected roots.
* Simplified parallel polynomial batch timing to use floating-point seconds while retaining the existing work estimates, 15/30-second budgets, and serial fallback. Batch sizes can differ near timing boundaries.
* Added a load-time check that the compiled library version matches the R package version, with reinstall guidance for mismatched installations.
* Added a package citation, available through `citation("RcppBigIntAlgos")`.

## Other

* Native code now requires C++17.
* Expanded continuous-integration checks across R versions and operating systems, including Linux ARM64, and added installation of the native GMP build dependencies on macOS.

# RcppBigIntAlgos 1.1.0

## Bug Fixes

* Applied the numeric input limit of `2^53 - 1` to the absolute value of negative inputs as well as to positive inputs. Larger integers must be supplied as character strings or `bigz` values.

## Other

* Migrated the R interface from Rcpp to cpp11 and replaced RcppThread with standard C++ threads for parallel sieving and elliptic-curve factorization.
* Replaced the bundled, modified GMP C++ header with the system `gmpxx.h`. Source builds now require the GMP C++ headers and a C++14-or-newer toolchain.
* Moved `gmp` from `Depends` to `Imports`. Loading RcppBigIntAlgos no longer attaches `gmp`; use `gmp::` or load `gmp` explicitly when calling its helpers directly.
* Replaced Travis CI with GitHub Actions for package checks and test coverage, and updated documentation links and examples.

# RcppBigIntAlgos 1.0.1

## Bug Fixes

* Corrected the formatting and completion of `showStats` output for smaller inputs and factorizations that finish before the quadratic-sieve stage.

## Improvements

* Increased the elliptic-curve search budget for larger inputs before falling back to the quadratic sieve.

# RcppBigIntAlgos 1.0.0

This release adds general prime factorization and includes the sieve improvements previously recorded under unreleased version 0.3.5.

## New Features

* Added vectorized `primeFactorizeBig()`, which combines trial division, Pollard's rho, Lenstra's elliptic-curve method, and the quadratic sieve. It returns `bigz` factors for a single input and optionally named lists for multiple inputs.
* Added parallel elliptic-curve factorization, controlled by `nThreads`, to search for smaller factors of large composite numbers before using the quadratic sieve.
* Added `showStats`, `skipPolRho`, `skipECM`, and `nThreads` to `divisorsBig()`, giving divisor generation the same factorization controls as `primeFactorizeBig()`.

## Interface Changes

* Removed `skipExtPolRho` from `quadraticSieve()`. This function now skips extended Pollard's rho and elliptic-curve factorization; use `primeFactorizeBig()` with `skipPolRho` and `skipECM` to control those stages. The initial trial division and bounded Pollard's rho pass remain part of `quadraticSieve()`.

## Performance

* Reduced GMP divisibility checks during relation collection by reusing sieve positions to identify which factor-base primes can divide each candidate.
* Reduced repeated division and modulo operations when advancing sieve positions between segments, and reorganized sieve-index storage for improved data locality.

# RcppBigIntAlgos 0.3.4

## Performance

* Reduced sieve working storage with smaller segments and 16-bit logarithm counters.
* Specialized marking for large factor-base primes to avoid repeated loop checks within a sieve segment.
* Replaced GMP modular inversion with integer arithmetic when computing sieve start positions.

## Improvements

* Clarified that interrupting a parallel factorization may take longer while the current batch of polynomials finishes.

# RcppBigIntAlgos 0.3.3

Includes the changes prepared for version 0.3.2.

## Bug Fixes

* Fixed additional invalid memory accesses in matrix reduction and sanitizer-reported problems in parallel solution search ([Issue #1](https://github.com/jwood000/RcppBigIntAlgos/issues/1)).

## Performance

* Packed binary matrix rows into bitsets, reducing matrix storage and allowing elimination to operate on whole groups of bits at once.
* Reduced unnecessary preallocation of relation storage and retuned factor-base and sieve-interval sizes.

# RcppBigIntAlgos 0.3.2

## Bug Fixes

* Guarded matrix reduction against reading a second row when only one row is available.

## Improvements

* Added matrix dimensions to the linear-algebra progress display when `showStats = TRUE` and clarified the reported MPQS timing.

# RcppBigIntAlgos 0.3.1

Includes the changes prepared for version 0.3.0.

## Bug Fixes

* Corrected an invalid URL in the README that affected package submission.

## Other

* Added tests for parallel factorizations and validation of thread-count and logical arguments.

# RcppBigIntAlgos 0.3.0

This version introduces parallel factorization and includes the segmented-sieve work previously recorded under unreleased version 0.2.5.

## New Features

* Added `nThreads` to `quadraticSieve()` for parallel polynomial sieving and factor extraction. The default remains a single thread.
* Added `skipExtPolRho` to `quadraticSieve()` to bypass the extended Pollard rho stage while retaining the initial bounded pass.
* Exported `stdThreadMax()` to report the C++ runtime's estimate of available concurrent threads.

## Improvements

* Expanded `showStats` output to report time spent in Pollard rho, sieving, and linear algebra, together with total factorization time.

## Performance

* Introduced segmented sieving to limit the working logarithm buffer and improve data locality for large inputs.
* Reduced the size of the linear-algebra problem by retaining only polynomial primes used by collected relations.
* Reworked relation storage and null-space generation to reduce copying and intermediate allocation.

## Other

* Switched native factorization code to GMP's C++ interface, using a bundled compatibility header for builds across supported platforms.

# RcppBigIntAlgos 0.2.4

Includes the changes listed under version 0.2.3.

## Improvements

* Corrected the links to `gmp::factorize()` in the `divisorsBig()` and `quadraticSieve()` help pages to target the appropriate help topic.

# RcppBigIntAlgos 0.2.3

## Performance

* Reduced memory use and arbitrary-precision arithmetic during sieving by calculating polynomial values only for candidates that pass the logarithmic threshold, instead of storing values for the entire sieve interval.
* Replaced a search for the second sieve starting position with a direct calculation and retuned candidate thresholds for the revised sieve.

## Other

* Separated single-polynomial processing into a helper in preparation for parallel sieving.
* Expanded factorization tests to cover larger semiprimes with known prime factors.

# RcppBigIntAlgos 0.2.2

The package is now named `RcppBigIntAlgos`, replacing `bigIntegerAlgos`. This release includes the work previously recorded under unreleased versions 0.2.0 and 0.2.1.

## New Features

* Added `showStats` to `quadraticSieve()` to report elapsed time, polynomial counts, and progress collecting smooth and partially smooth relations.
* `quadraticSieve()` now accepts negative integers, returning `-1` followed by the prime factors of the absolute value.
* Long quadratic-sieve calculations now check for user interrupts.

## Bug Fixes

* Fixed lost multiplicities when perfect-power reduction leaves a prime cofactor in `quadraticSieve()`.
* Added bounds checks and dynamic growth for GMP storage used by polynomial primes and large cofactors, and improved cleanup of temporary GMP allocations.

## Improvements

* `divisorsBig()` now uses the quadratic sieve when factoring sufficiently large inputs before generating their divisors.
* Added explicit errors for missing or fractional numeric inputs and numeric inputs greater than `2^53 - 1`, with guidance to use `bigz` or character inputs for larger integers.

## Performance

* Added partial-relation matching so sieve candidates with the same remaining cofactor can contribute a usable relation.
* Reduced relation-storage overhead by keeping lists of prime-factor indices and constructing the linear-algebra matrix after relation collection. Retuned factor-base sizes and candidate thresholds for different input sizes.

## Other

* Moved the native interface to Rcpp and adopted C++11 throughout the build. Added RcppThread as a build dependency and removed the old GMP-derived C++ wrapper and configure files.
* Added algorithm references and updated package credits to acknowledge Mike Tryczak and the Free Software Foundation.
* Added continuous-integration checks and coverage reporting.

# RcppBigIntAlgos 0.1.2

## Bug Fixes

* Fixed additional Solaris compilation errors in the quadratic sieve caused by ambiguous calls to numeric functions.

# RcppBigIntAlgos 0.1.1

## Bug Fixes

* Fixed Solaris compilation errors in divisor generation caused by ambiguous calls to numeric functions.

## Improvements

* Adjusted the quadratic sieve thresholds used when searching for smooth numbers.

## Other

* Enabled C++11 for Windows builds to address compiler warnings about `long long`.

# RcppBigIntAlgos 0.1.0

## New Features

* Initial release as `bigIntegerAlgos`, providing `quadraticSieve()` for prime factorization and vectorized `divisorsBig()` for divisor generation.
