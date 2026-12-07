# Run from the repository root:
# Rscript --vanilla .github/development/test-exact-division.R [source-root] [results.rds]
# A result file permits exact before/after comparison in separate R processes.

main <- function(root, output = NULL) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    extract <- function(file, first, after) {
        lines <- readLines(file.path(root, "src", file))
        begin <- grep(first, lines)
        end <- grep(after, lines)
        stopifnot(length(begin) == 1L, length(end) == 1L, end > begin)
        lines[seq.int(begin, end - 1L)]
    }
    rho <- extract("PollardRho.cpp", "^void TrialDivision\\(",
                   "^void GetPrimeFactors\\(")
    constrained <- extract("PrimeFactorUtils.cpp",
                           "^void PollardRhoWithConstraint\\(",
                           "^void QuadraticSieveRecurse\\(")
    sieve <- extract("SieveUtils.cpp", "^int int_invert\\(",
                     "^std::vector<int> GetPrimesQuadRes\\(")
    polynomial <- readLines(file.path(root, "src", "MultiPoly.cpp"))
    stopifnot(identical(polynomial[[1L]], '#include "MultPoly.h"'))
    polynomial <- polynomial[-1L]
    include <- function(...) sprintf('#include %s', encodeString(
        normalizePath(file.path(root, ...), winslash = "/", mustWork = TRUE),
        quote = '"'))
    # These wrappers independently enforce GMP's precondition before every
    # changed call, without adding checks or entry points to the package.
    checked <- '
std::size_t checkedUiCount = 0, checkedBigCount = 0;
void checked_divexact_ui(mpz_ptr q, mpz_srcptr n, unsigned long d) {
    if (!d || !mpz_divisible_ui_p(n, d))
        throw std::runtime_error("Non-exact unsigned division");
    ++checkedUiCount;
    mpz_divexact_ui(q, n, d);
}
void checked_divexact(mpz_ptr q, mpz_srcptr n, mpz_srcptr d) {
    if (!mpz_sgn(d) || !mpz_divisible_p(n, d))
        throw std::runtime_error("Non-exact big-integer division");
    ++checkedBigCount;
    mpz_divexact(q, n, d);
}
#undef mpz_divexact_ui
#define mpz_divexact_ui checked_divexact_ui
#undef mpz_divexact
#define mpz_divexact checked_divexact
'
    script <- commandArgs(FALSE)
    script <- sub("^--file=", "", script[grepl("^--file=", script)])
    stopifnot(length(script) == 1L)
    wrapper <- readLines(file.path(dirname(script), "test-exact-division.cpp"))
    combined <- any(grepl("hash64partial", polynomial, fixed = TRUE))
    code <- paste(c('#include <cpp11.hpp>', '#include <gmpxx.h>',
        '#include <algorithm>', '#include <stdexcept>', '#include <sstream>',
        if (combined) '#define COMBINED_PENDING_PARTIALS',
        include("inst", "include", "Primes.h"),
        include("inst", "include", "MultPoly.h"),
        include("src", "TonelliShanks.cpp"), checked,
        rho, constrained, sieve, polynomial, wrapper), collapse = "\n")
    oldLibs <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(oldLibs)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = oldLibs), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX14")

    results <- list()
    verify <- function(mode, powers) {
        input <- prod(gmp::as.bigz(names(powers))^powers)
        answer <- native$run_division_factors(as.character(input), mode)
        stopifnot(length(answer$factors) == length(answer$lengths),
                  all(answer$lengths > 0L),
                  all(gmp::isprime(gmp::as.bigz(answer$factors)) > 0L))
        actual <- if (length(answer$factors))
            tapply(answer$lengths, answer$factors, sum) else integer(0)
        residual <- gmp::as.bigz(answer$residual)
        expected <- powers
        if (mode == 0L && residual > 1) {
            stopifnot(as.character(residual) %in% names(expected))
            expected[[as.character(residual)]] <-
                expected[[as.character(residual)]] - 1L
            expected <- expected[expected > 0L]
        }
        stopifnot(setequal(names(actual), names(expected)),
                  all(actual[names(expected)] == expected))
        product <- prod(gmp::as.bigz(answer$factors)^answer$lengths)
        if (mode == 0L) product <- product * residual
        if (mode == 2L) stopifnot(residual == 1)
        stopifnot(isTRUE(product == input))
        results[[length(results) + 1L]] <<- answer
    }
    trialCases <- list(c("2" = 30L, "3" = 5L, "5" = 2L, "4001" = 1L),
                       c("3" = 20L, "7" = 3L), c("4001" = 1L),
                       c("2" = 120L, "3" = 40L, "10007" = 1L), integer(0))
    rhoCases <- list(c("3" = 4L), c("2" = 4L, "3" = 1L, "13" = 2L),
                     c("7" = 1L, "11" = 1L, "13" = 1L),
                     c("4001" = 1L, "4003" = 1L),
                     c("101" = 3L, "103" = 2L), integer(0))
    for (powers in trialCases) verify(0L, powers)
    for (mode in 1:2) for (powers in rhoCases) verify(mode, powers)
    factorCount <- length(results)
    factorDivisions <- native$division_counts()
    summaries <- list()
    for (value in c("1022117", "10097063",
        "7293469445285646172092483905177589838606665884410340391954917800303813280275279")) {
        for (segment in c(32L, 64L)) {
            answer <- native$run_division_polynomials(value, segment)
            results[[length(results) + 1L]] <- answer
            summaries[[length(summaries) + 1L]] <- unlist(answer[-1L])
        }
    }
    totals <- Reduce(`+`, summaries)
    stopifnot(all(totals > 0L))
    divisions <- native$division_counts()
    # A pre-change checkout has no calls to instrument; it is still checked
    # against the same mathematical invariants and fixed factors above.
    if (any(grepl("mpz_divexact", c(rho, constrained, polynomial)))) {
        stopifnot(all(factorDivisions > 0L), divisions[[1L]] > factorDivisions[[1L]])
    }
    if (!is.null(output)) saveRDS(results, output)
    cat(sprintf("Passed %d factorization cases and 6 MPQS collections (72 polynomials).\n",
                factorCount))
    cat("Relations:", paste(names(totals), totals, collapse = ", "), "\n")
    cat("Checked exact divisions: unsigned =", divisions[[1L]],
        "; big integer =", divisions[[2L]], "\n")
}
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 2L)
main(if (length(args)) args[[1L]] else ".",
     if (length(args) == 2L) args[[2L]] else NULL)
