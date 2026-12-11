\name{NEWS}
\title{News for Package \pkg{RcppBigIntAlgos}}

\section{Changes in RcppBigIntAlgos version 1.1.2}{
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed compilation failures on Linux with Clang 23 by explicitly
            including \code{<functional>} wherever \code{std::ref},
            \code{std::cref}, or \code{std::greater} is used
            (\href{https://github.com/jwood000/RcppBigIntAlgos/pull/32}{PR #32}).
        }
    }
    \subsection{Other}{
        \itemize{
            \item Added Linux CI checks with R-devel, Clang 23, and libc++ to catch
            missing standard-library headers.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 1.1.1 (2026-12-10)}{
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed ECM curve-parameter overflow on platforms with 32-bit
            \code{unsigned long}, including Windows, by squaring the curve seed
            in GMP.
            \item Fixed scalar thread-count validation performing an out-of-range
            floating-to-integer conversion before rejecting infinite or excessively
            large inputs.
            \item Fixed quadratic-sieve solution search skipping all attempts when
            the requested thread count exceeds the attempt budget, and skipping
            valid dependencies in rank-zero relation matrices. Empty relation sets
            now return safely.
            \item Fixed quadratic-sieve reconstruction returning noncomplementary
            or trivial factors when a relation shares a factor with the input.
            A proper divisor now determines its exact complementary factor.
            \item Fixed divisor-count and encoded-output size overflow in
            \code{divisorsBig()}. Results beyond the representation limits now
            produce an error before unsafe allocation or arithmetic.
            \item Fixed parallel ECM continuing to schedule curves after finding a
            factor, allowing the final worker to exceed its stage boundary, and
            overflowing worker-count calculations for oversized requests.
            \item Fixed lost prime-factor multiplicities after perfect-power reduction
            in extended Pollard rho and recursive ECM-to-QS fallback, which could
            produce incomplete factorizations in
            \code{primeFactorizeBig()} and missing divisors in \code{divisorsBig()}.
            \item Fixed a crash when \code{divisorsBig()} receives \code{-1},
            either alone or in a vector. The divisors of \code{-1} are now
            correctly returned as \code{-1} and \code{1}.
            \item Added bounds and metadata checks when reading raw \code{bigz}
            inputs, so malformed headers, signs, and truncated payloads produce
            errors before unsafe reads or allocations. Corrected decoding of
            vectors containing leading zero magnitude words.
            \item Fixed scalar integer and logical \code{NA} inputs being
            factored as integers. \code{primeFactorizeBig()},
            \code{quadraticSieve()}, and \code{divisorsBig()} now reject them
            with the existing missing-input error.
            \item Fixed constrained Pollard rho discarding unfinished cofactors
            when a recursive call exhausts its iteration budget. These cofactors
            are now retained for later factorization stages.
            \item Fixed GMP allocation leaks during divisor generation by
            automatically releasing the divisor storage and temporary large
            integers used by \code{divisorsBig()}.
            \item Fixed empty inputs returning an uninitialized integer.
            \code{primeFactorizeBig()}, \code{quadraticSieve()}, and
            \code{divisorsBig()} now return an unnamed empty vector of class
            \code{bigz} for empty inputs.
            \item Fixed invalid work estimates after parallel polynomial batches
            reach or exceed the relation target. When more relations are needed,
            invalid or empty batch estimates now trigger the existing serial fallback.
        }
    }
    \subsection{Improvements}{
        \itemize{
            \item Scan MPQS log buffers in blocks of 128 entries, skipping blocks
            whose maximum does not exceed the existing cutoff while preserving
            candidate order.
            \item Test the residual after trial division for primality before
            attempting bounded Pollard rho.
            \item Use modular exponentiation for large accumulated powers during
            quadratic-sieve reconstruction, retaining exact powers for small
            intermediates.
            \item Removed a redundant large-integer remainder from each prime's
            MPQS sieve-root setup by reusing the computed roots.
            \item Release the elimination matrix and column permutation before
            dependency reconstruction, and read smooth and partial intervals
            directly without copying their large integers.
            \item Generate the ECM prime table with one bound-based, odd-only sieve,
            including the required lookahead prime and preserving stage exponents
            and curve scheduling. Removed the unused prime-count generator and
            its helpers.
            \item Construct the full quadratic-sieve nullspace basis deterministically
            in packed 64-bit words, using additional words when nullity exceeds 64.
            Dependency selection can use every basis vector; search order is
            unchanged for nullities up to 64.
            \item Combined pending partial-relation factors and intervals in one
            map, moved completed relation payloads into their final storage,
            and transferred unmatched map nodes directly between workers and
            the master.
            \item Removed temporary numeric and integer vector copies during
            input conversion while retaining validation and input values.
            \item Avoided shifting the exponent vector when skipping the sign
            column during quadratic-sieve square-root reconstruction.
            \item Reduced quadratic-sieve dependency-search work by reading packed
            selection masks directly and computing sampling limits with native arithmetic.
            \item Reuse temporary index-vector storage during matrix elimination
            and nullspace back-substitution.
            \item Avoided redundant modular exponentiation in Tonelli-Shanks by
            reusing successive squares and an already-computed power.
            \item Reduced MPQS sieve-root setup work by using 64-bit modular
            arithmetic after reducing the large polynomial coefficients.
            \item Reduced Pollard rho iteration work by using absolute differences in
            batched GCD products.
            \item Skipped zero-exponent terms during quadratic-sieve square-root
            reconstruction.
            \item Reduced temporary GMP allocations in ECM point addition by reusing
            existing scratch integers.
            \item Avoided repeated exponentiation during divisor generation by
            building consecutive prime powers incrementally.
            \item Use GMP exact division where trial division, Pollard rho, and
            directly tested quadratic-sieve candidates have already established
            divisibility.
            \item Avoided redundant exponentiation during perfect-power reduction
            by using GMP's exact-root result, preserving reduced bases and multiplicities.
            \item Reduced quadratic-sieve dependency-search work by skipping
            unselected basis rows and accumulating factor exponents in matrix row
            order, preserving sampled dependencies and reconstruction.
            \item Reduced ECM scalar-traversal overhead by reading bits directly
            while preserving curve calculations and search order.
            \item Reduced Tonelli-Shanks polynomial setup work by using GMP's
            Legendre symbol for the nonresidue search, preserving the selected roots.
            \item Simplified parallel polynomial batch timing to use floating-point
            seconds while retaining the existing work estimates, 15/30-second
            budgets, and serial fallback. Batch sizes can differ near timing boundaries.
            \item Added a load-time check that the compiled library version matches
            the R package version, with reinstall guidance for mismatched
            installations.
            \item Added a package citation, available through
            \code{citation("RcppBigIntAlgos")}.
        }
    }
    \subsection{Other}{
        \itemize{
            \item Native code now requires C++17.
            \item Expanded continuous-integration checks across R versions and
            operating systems, including Linux ARM64, and added installation of the
            native GMP build dependencies on macOS.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 1.1.0 (2023-08-16)}{
    \subsection{Bug Fixes}{
        \itemize{
            \item Applied the numeric input limit of \code{2^53 - 1} to the absolute
            value of negative inputs as well as to positive inputs. Larger integers
            must be supplied as character strings or \code{bigz} values.
        }
    }
    \subsection{Other}{
        \itemize{
            \item Migrated the R interface from Rcpp to cpp11 and replaced RcppThread
            with standard C++ threads for parallel sieving and elliptic-curve
            factorization.
            \item Replaced the bundled, modified GMP C++ header with the system
            \code{gmpxx.h}. Source builds now require the GMP C++ headers and a
            C++14-or-newer toolchain.
            \item Moved \code{gmp} from \code{Depends} to \code{Imports}. Loading
            RcppBigIntAlgos no longer attaches \code{gmp}; use \code{gmp::} or load
            \code{gmp} explicitly when calling its helpers directly.
            \item Replaced Travis CI with GitHub Actions for package checks and test
            coverage, and updated documentation links and examples.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 1.0.1 (2021-01-08)}{
    \subsection{Bug Fixes}{
        \itemize{
            \item Corrected the formatting and completion of \code{showStats} output
            for smaller inputs and factorizations that finish before the
            quadratic-sieve stage.
        }
    }
    \subsection{Improvements}{
        \itemize{
            \item Increased the elliptic-curve search budget for larger inputs before
            falling back to the quadratic sieve.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 1.0.0 (2020-12-15)}{
    This release adds general prime factorization and includes the sieve improvements
    previously recorded under unreleased version 0.3.5.

    \subsection{New Features}{
        \itemize{
            \item Added vectorized \code{primeFactorizeBig()}, which combines trial
            division, Pollard's rho, Lenstra's elliptic-curve method, and the
            quadratic sieve. It returns \code{bigz} factors for a single input and
            optionally named lists for multiple inputs.
            \item Added parallel elliptic-curve factorization, controlled by
            \code{nThreads}, to search for smaller factors of large composite numbers
            before using the quadratic sieve.
            \item Added \code{showStats}, \code{skipPolRho}, \code{skipECM}, and
            \code{nThreads} to \code{divisorsBig()}, giving divisor generation the
            same factorization controls as \code{primeFactorizeBig()}.
        }
    }
    \subsection{Interface Changes}{
        \itemize{
            \item Removed \code{skipExtPolRho} from \code{quadraticSieve()}. This
            function now skips extended Pollard's rho and elliptic-curve
            factorization; use \code{primeFactorizeBig()} with \code{skipPolRho} and
            \code{skipECM} to control those stages. The initial trial division and
            bounded Pollard's rho pass remain part of \code{quadraticSieve()}.
        }
    }
    \subsection{Performance}{
        \itemize{
            \item Reduced GMP divisibility checks during relation collection by
            reusing sieve positions to identify which factor-base primes can divide
            each candidate.
            \item Reduced repeated division and modulo operations when advancing sieve
            positions between segments, and reorganized sieve-index storage for
            improved data locality.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 0.3.4 (2020-11-05)}{
    \subsection{Performance}{
        \itemize{
            \item Reduced sieve working storage with smaller segments and 16-bit
            logarithm counters.
            \item Specialized marking for large factor-base primes to avoid repeated
            loop checks within a sieve segment.
            \item Replaced GMP modular inversion with integer arithmetic when
            computing sieve start positions.
        }
    }
    \subsection{Improvements}{
        \itemize{
            \item Clarified that interrupting a parallel factorization may take longer
            while the current batch of polynomials finishes.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 0.3.3 (2020-10-14)}{
    Includes the changes prepared for version 0.3.2.

    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed additional invalid memory accesses in matrix reduction and
            sanitizer-reported problems in parallel solution search
            (\href{https://github.com/jwood000/RcppBigIntAlgos/issues/1}{Issue #1}).
        }
    }
    \subsection{Performance}{
        \itemize{
            \item Packed binary matrix rows into bitsets, reducing matrix storage and
            allowing elimination to operate on whole groups of bits at once.
            \item Reduced unnecessary preallocation of relation storage and retuned
            factor-base and sieve-interval sizes.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 0.3.2 (Never Released)}{
    \subsection{Bug Fixes}{
        \itemize{
            \item Guarded matrix reduction against reading a second row when only one
            row is available.
        }
    }
    \subsection{Improvements}{
        \itemize{
            \item Added matrix dimensions to the linear-algebra progress display when
            \code{showStats = TRUE} and clarified the reported MPQS timing.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 0.3.1 (2020-09-28)}{
    Includes the changes prepared for version 0.3.0.

    \subsection{Bug Fixes}{
        \itemize{
            \item Corrected an invalid URL in the README that affected package
            submission.
        }
    }
    \subsection{Other}{
        \itemize{
            \item Added tests for parallel factorizations and validation of
            thread-count and logical arguments.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 0.3.0 (Never Released)}{
    This version introduces parallel factorization and includes the segmented-sieve
    work previously recorded under unreleased version 0.2.5.

    \subsection{New Features}{
        \itemize{
            \item Added \code{nThreads} to \code{quadraticSieve()} for parallel
            polynomial sieving and factor extraction. The default remains a single
            thread.
            \item Added \code{skipExtPolRho} to \code{quadraticSieve()} to bypass the
            extended Pollard rho stage while retaining the initial bounded pass.
            \item Exported \code{stdThreadMax()} to report the C++ runtime's estimate
            of available concurrent threads.
        }
    }
    \subsection{Improvements}{
        \itemize{
            \item Expanded \code{showStats} output to report time spent in Pollard
            rho, sieving, and linear algebra, together with total factorization time.
        }
    }
    \subsection{Performance}{
        \itemize{
            \item Introduced segmented sieving to limit the working logarithm buffer
            and improve data locality for large inputs.
            \item Reduced the size of the linear-algebra problem by retaining only
            polynomial primes used by collected relations.
            \item Reworked relation storage and null-space generation to reduce
            copying and intermediate allocation.
        }
    }
    \subsection{Other}{
        \itemize{
            \item Switched native factorization code to GMP's C++ interface, using a
            bundled compatibility header for builds across supported platforms.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 0.2.4 (2020-06-23)}{
    Includes the changes listed under version 0.2.3.

    \subsection{Improvements}{
        \itemize{
            \item Corrected the links to \code{gmp::factorize()} in the
            \code{divisorsBig()} and \code{quadraticSieve()} help pages to target the
            appropriate help topic.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 0.2.3 (Never Released)}{
    \subsection{Performance}{
        \itemize{
            \item Reduced memory use and arbitrary-precision arithmetic during sieving
            by calculating polynomial values only for candidates that pass the
            logarithmic threshold, instead of storing values for the entire sieve
            interval.
            \item Replaced a search for the second sieve starting position with a
            direct calculation and retuned candidate thresholds for the revised sieve.
        }
    }
    \subsection{Other}{
        \itemize{
            \item Separated single-polynomial processing into a helper in preparation
            for parallel sieving.
            \item Expanded factorization tests to cover larger semiprimes with known
            prime factors.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 0.2.2 (2020-04-19)}{
    The package is now named \code{RcppBigIntAlgos}, replacing \code{bigIntegerAlgos}.
    This release includes the work previously recorded under unreleased versions 0.2.0
    and 0.2.1.

    \subsection{New Features}{
        \itemize{
            \item Added \code{showStats} to \code{quadraticSieve()} to report elapsed
            time, polynomial counts, and progress collecting smooth and partially
            smooth relations.
            \item \code{quadraticSieve()} now accepts negative integers, returning
            \code{-1} followed by the prime factors of the absolute value.
            \item Long quadratic-sieve calculations now check for user interrupts.
        }
    }
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed lost multiplicities when perfect-power reduction leaves a
            prime cofactor in \code{quadraticSieve()}.
            \item Added bounds checks and dynamic growth for GMP storage used by
            polynomial primes and large cofactors, and improved cleanup of temporary
            GMP allocations.
        }
    }
    \subsection{Improvements}{
        \itemize{
            \item \code{divisorsBig()} now uses the quadratic sieve when factoring
            sufficiently large inputs before generating their divisors.
            \item Added explicit errors for missing or fractional numeric inputs and
            numeric inputs greater than \code{2^53 - 1}, with guidance to use
            \code{bigz} or character inputs for larger integers.
        }
    }
    \subsection{Performance}{
        \itemize{
            \item Added partial-relation matching so sieve candidates with the same
            remaining cofactor can contribute a usable relation.
            \item Reduced relation-storage overhead by keeping lists of prime-factor
            indices and constructing the linear-algebra matrix after relation
            collection. Retuned factor-base sizes and candidate thresholds for
            different input sizes.
        }
    }
    \subsection{Other}{
        \itemize{
            \item Moved the native interface to Rcpp and adopted C++11 throughout the
            build. Added RcppThread as a build dependency and removed the old
            GMP-derived C++ wrapper and configure files.
            \item Added algorithm references and updated package credits to
            acknowledge Mike Tryczak and the Free Software Foundation.
            \item Added continuous-integration checks and coverage reporting.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 0.1.2 (2018-04-30)}{
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed additional Solaris compilation errors in the quadratic sieve
            caused by ambiguous calls to numeric functions.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 0.1.1 (2018-04-25)}{
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed Solaris compilation errors in divisor generation caused by
            ambiguous calls to numeric functions.
        }
    }
    \subsection{Improvements}{
        \itemize{
            \item Adjusted the quadratic sieve thresholds used when searching for
            smooth numbers.
        }
    }
    \subsection{Other}{
        \itemize{
            \item Enabled C++11 for Windows builds to address compiler warnings about
            \code{long long}.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 0.1.0 (2018-04-11)}{
    \subsection{New Features}{
        \itemize{
            \item Initial release as \code{bigIntegerAlgos}, providing
            \code{quadraticSieve()} for prime factorization and vectorized
            \code{divisorsBig()} for divisor generation.
        }
    }
}
