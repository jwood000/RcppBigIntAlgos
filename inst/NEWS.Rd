\name{NEWS}
\title{News for Package \pkg{RcppBigIntAlgos}}

\section{Changes in RcppBigIntAlgos version 1.1.1 (unreleased)}{
    \subsection{Bug Fixes}{
        \itemize{
            \item Fixed lost prime-factor multiplicities after perfect-power
            reduction in extended Pollard rho, which could produce incomplete
            factorizations in \code{primeFactorizeBig()} and missing divisors
            in \code{divisorsBig()}.
        }
    }
}

\section{Changes in RcppBigIntAlgos version 1.1.0 (2023-08-16)}{
    \itemize{
        \item Migrated from Rcpp to cpp11
        \item Fixed C++ requirements per new CRAN policy
        \item Added github actions
        \item Dropped RcppThread in favor of the standard library
    }
}

\section{Changes in RcppBigIntAlgos version 1.0.1 (2020-01-09)}{
    \itemize{
        \item Fixed showStats option for smaller numbers
    }
}

\section{Changes in RcppBigIntAlgos version 1.0.0 (2020-12-15)}{
    \itemize{
        \item Added generalized prime factorization function
        \code{primeFactorizeBig} which now can utilize the elliptic curve method.
        \item Slightly changed the interface to be more consistent.
    }
}

\section{Changes in RcppBigIntAlgos version 0.3.5 (Never Released)}{
    \itemize{
        \item Improved divisibility checking and data locality for greater efficiency.
    }
}

\section{Changes in RcppBigIntAlgos version 0.3.4 (2020-11-05)}{
    \itemize{
        \item Improved sieving and tuning for greater efficiency.
    }
}

\section{Changes in RcppBigIntAlgos version 0.3.3 (2020-10-14)}{
    \itemize{
        \item Now using bitset for more efficient linear algebra.
        \item Also fixed additional memory issues. Confirmed fix by running
        rhub::check_with_sanitizers(), rhub::check_with_valgrind(), as well as
        running custom docker clang-ASAN.
    }
}

\section{Changes in RcppBigIntAlgos version 0.3.2 (Never Released)}{
    \itemize{
        \item Fixed ASAN/UBSAN/valgrind issue. See
        \url{https://github.com/jwood000/RcppBigIntAlgos/issues/1} for more information.
    }
}

\section{Changes in RcppBigIntAlgos version 0.3.1 (2020-09-28)}{
    \itemize{
        \item Fixed URL in README
    }
}

\section{Changes in RcppBigIntAlgos version 0.3.0 (Never Released)}{
    \itemize{
        \item Multiple threads can now be used.
        \item Switched completely to gmpxx. Had to copy gmpxx source and modify
        in order to easily build on all platforms.
    }
}

\section{Changes in RcppBigIntAlgos version 0.2.5 (Never Released)}{
    \itemize{
        \item Improved efficiency of quadraticSieve by segmenting the sieving
        portion. For larger number (greater than 65 decimal digits) it has a
        great impact.
    }
}

\section{Changes in RcppBigIntAlgos version 0.2.4 (2020-06-23)}{
    \itemize{
        \item Fixed link in documentation in accordance with the new policy
        in Writing R Extensions (section: Cross-references)
    }
}

\section{Changes in RcppBigIntAlgos version 0.2.3 (Never Released)}{
    \itemize{
        \item Replaced array of precalculated interval values by only
        calculating interval values that meet the threshold. This greatly
        improves efficiency.
        \item Refactored portions of the algorithm in preparation for parallel computing.
        \item Improved helper algorithm (i.e. sieveLists in SieveUtils.cc)
    }
}

\section{Changes in RcppBigIntAlgos version 0.2.2 (2020-04-19)}{
    \itemize{
        \item Added "Free Software Foundation, Inc." as copy right holder in DESCRIPTION
        \item Adjusted sieving factors for improved efficiency, especially on
        numbers with greater than 50 digits
        \item Improved efficiency by utilizing more light weight data structures
        \item Added safety measures to ensure mpz_t arrays don't overflow
    }
}

\section{Changes in RcppBigIntAlgos version 0.2.1 (Never Released)}{
    \itemize{
        \item Added references in DESCRIPTION file
        \item Added Mike Tryczak as contributor
        \item One can now see summary statistics via the showStats parameter
        in the quadraticSieve function
    }
}

\section{Changes in RcppBigIntAlgos version 0.2.0 (Never Released)}{
    \itemize{
        \item Now uses Rcpp & RcppThread (Multiple threads are not enabled
        yet, but will be the focus of the next major release)
        \item Changed the package name to be more in line with the related RcppAlgos package
        \item Major overhaul of quadratic sieve algorithm
        \item You can now safely interrupt execution
        \item Removed config files and classes associated with the gmp R library
        \item Now uses C++11
        \item quadraticSieve now accepts negative numbers. It behaves similarly to gmp::factorize
    }
}

\section{Changes in RcppBigIntAlgos version 0.1.2 (2018-04-30)}{
    \itemize{
        \item Fixed additional error found on Solaris flavor in quadraticsieve.cc
    }
}

\section{Changes in RcppBigIntAlgos version 0.1.1 (2018-04-25)}{
    \itemize{
        \item Fixed error associated with the Solaris flavor in factorization.cc file.
        \item Forced complilation with C++11 on Windows build only (see
        Makevars.win) to address the following warnings : "ISO C++ 1998 does
        not support 'long long' [-Wlong-long]"
        \item Slightly altered factors that determine the cutoff point for
        sieving the log sum of the prime decomposition of the sieving interval constituents
    }
}

\section{Changes in RcppBigIntAlgos version 0.1.0 (2018-04-11)}{
    \itemize{
        \item Initial Release
    }
}
