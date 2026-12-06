# Manual development checks; not invoked by R CMD check or CI.
# Rscript --vanilla .github/development/test-perfect-powers.R [source-root]

main <- function(root) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    source <- readLines(file.path(root, "src", "PrimeFactorUtils.cpp"))
    first <- grep("^std::size_t GetPower\\(", source)
    after <- grep("^void PollardRhoWithConstraint\\(", source)
    stopifnot(length(first) == 1L, length(after) == 1L, first < after)
    helper <- source[seq.int(first, after - 1L)]
    primes <- normalizePath(file.path(root, "inst", "include", "Primes.h"),
                            winslash = "/", mustWork = TRUE)
    wrapper <- '
[[cpp11::register]]
cpp11::writable::list reduce_perfect_power(std::string value) {
    mpz_class n(value);
    if (n <= 1) cpp11::stop("The GetPower fixture must exceed one");
    const std::size_t power = GetPower(n);
    using namespace cpp11::literals;
    return {"base"_nm = n.get_str(), "power"_nm = std::to_string(power)};
}

[[cpp11::register]]
int first_fallback_exponent() {
    return std::accumulate(primesDiffPR.begin(), primesDiffPR.end(), 2);
}
'
    # Extract the production helper verbatim and include the production prime
    # table; no duplicate algorithm or installed test entry point is needed.
    code <- paste(c('#include <cpp11.hpp>', '#include <gmpxx.h>',
                    '#include <numeric>', '#include <string>',
                    sprintf('#include %s', encodeString(primes, quote = '"')),
                    helper, wrapper), collapse = "\n")
    oldLibs <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(oldLibs)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = oldLibs), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX14")

    count <- 0L
    check <- function(value, expectedBase, expectedPower) {
        value <- gmp::as.bigz(value)
        expectedBase <- gmp::as.bigz(expectedBase)
        stopifnot(value > 1, expectedBase > 1)
        actual <- native$reduce_perfect_power(as.character(value))
        stopifnot(identical(actual$base, as.character(expectedBase)),
                  identical(actual$power, as.character(expectedPower)),
                  gmp::as.bigz(actual$base)^as.integer(actual$power) == value)
        count <<- count + 1L
    }

    # None of these bases is itself a perfect power. Their known prime
    # factorizations make the expected maximal exponent independent of GMP's
    # root-extraction result (6 = 2*3 and 1001 = 7*11*13).
    for (base in c(2L, 3L, 17L, 6L, 1001L)) {
        base <- gmp::as.bigz(base)
        for (power in c(1L, 2L, 3L, 4L, 6L, 8L, 9L, 12L,
                        25L, 49L, 64L, 101L)) {
            check(base^power, base, power)
        }
    }

    # Nested powers must multiply their exponents, including composite bases.
    for (fixture in list(c(2L, 6L), c(11L, 2L), c(6L, 6L), c(1001L, 12L))) {
        primitive <- gmp::as.bigz(fixture[1L])
        for (outer in c(2L, 3L, 5L, 7L)) {
            check((primitive^fixture[2L])^outer,
                  primitive, fixture[2L] * outer)
        }
    }

    # This 120-digit base has prime exponents 1 and 250, hence is not a
    # perfect power. Its powers exercise multiword roots well beyond 100 digits.
    largeBase <- gmp::as.bigz(2) * gmp::as.bigz(3)^250L
    for (power in c(2L, 3L, 5L, 6L, 12L)) check(largeBase^power, largeBase, power)

    # Fixed non-powers immediately beside small squares, cubes, and sixth
    # powers must remain unchanged; the two large cases have coprime exponents.
    for (value in c(63L, 65L, 80L, 82L, 124L, 126L, 215L, 217L, 255L, 257L)) {
        check(value, value, 1L)
    }
    for (powers in list(c(1000L, 1001L), c(2000L, 1L))) {
        value <- gmp::as.bigz(2)^powers[1L] * gmp::as.bigz(3)^powers[2L]
        check(value, value, 1L)
    }

    # The table loop advances to 3989 before the fallback begins. Check both
    # that boundary and the next prime, plus a mixed exponent reduced in stages.
    stopifnot(native$first_fallback_exponent() == 3989L)
    for (base in c(2L, 6L, 1001L)) {
        base <- gmp::as.bigz(base)
        for (power in c(3989L, 4001L, 8002L)) check(base^power, base, power)
    }
    cat(sprintf("All %d native perfect-power cases passed.\n", count))
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
