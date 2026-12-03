# Run from the repository root with:
# Rscript .github/development/test-constrained-rho.R [source-root]
# The optional root allows the same checks to run against a pre-fix checkout.

main <- function(root) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    source <- readLines(file.path(root, "src", "PrimeFactorUtils.cpp"))
    first <- grep("^void PollardRhoWithConstraint\\(", source)
    after <- grep("^void QuadraticSieveRecurse\\(", source)
    stopifnot(length(first) == 1L, length(after) == 1L, after > first)

    # Compile the production helper verbatim, rather than maintaining a copy
    # of the algorithm or adding a test-only entry point to the package.
    helper <- source[seq.int(first, after - 1L)]
    primes <- normalizePath(file.path(root, "inst", "include", "Primes.h"),
                            winslash = "/", mustWork = TRUE)
    wrapper <- '
[[cpp11::register]]
cpp11::writable::list run_constrained_rho(
    std::string value, int limit, int multiplier,
    cpp11::strings initialFactors, cpp11::integers initialLengths
) {
    mpz_class n(value);
    std::vector<mpz_class> factors;
    std::vector<std::size_t> lengths;
    for (R_xlen_t i = 0; i < initialFactors.size(); ++i) {
        factors.emplace_back(std::string(initialFactors[i]));
        lengths.push_back(initialLengths[i]);
    }

    PollardRhoWithConstraint(n, 1, factors, lengths, limit, multiplier);

    cpp11::writable::strings outFactors(factors.size());
    cpp11::writable::integers outLengths(lengths.size());
    for (std::size_t i = 0; i < factors.size(); ++i) {
        outFactors[i] = factors[i].get_str();
        outLengths[i] = lengths[i];
    }
    using namespace cpp11::literals;
    return {"residual"_nm = n.get_str(), "factors"_nm = outFactors,
            "lengths"_nm = outLengths};
}
'
    code <- paste(c(
        '#include <cpp11.hpp>', '#include <gmpxx.h>', '#include <vector>',
        sprintf('#include %s', encodeString(primes, quote = '"')),
        helper, wrapper
    ), collapse = "\n")

    oldLibs <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(oldLibs)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = oldLibs), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX14")

    product <- function(factors, lengths) {
        prod(gmp::as.bigz(factors)^lengths)
    }
    verify <- function(result, input, multiplier, expectedResidual,
                       expectedFactors, seedFactors, seedLengths) {
        stopifnot(identical(result$residual, expectedResidual),
                  length(result$factors) == length(result$lengths),
                  all(result$lengths > 0L))
        prefix <- seq_along(seedFactors)
        stopifnot(identical(result$factors[prefix], seedFactors),
                  identical(result$lengths[prefix], seedLengths))
        new <- seq_along(result$factors) > length(seedFactors)
        factors <- result$factors[new]
        lengths <- result$lengths[new]
        stopifnot(all(gmp::isprime(gmp::as.bigz(factors)) > 0L))
        actual <- if (length(factors)) tapply(lengths, factors, sum) else
            integer(0)
        stopifnot(setequal(names(actual), names(expectedFactors)),
                  all(actual[names(expectedFactors)] == expectedFactors * multiplier))

        # Existing factors are already weighted; only the input and returned
        # residual are raised to this call's multiplier.
        expected <- gmp::as.bigz(input)^multiplier *
            product(seedFactors, seedLengths)
        reconstructed <- gmp::as.bigz(result$residual)^multiplier *
            product(result$factors, result$lengths)
        stopifnot(isTRUE(reconstructed == expected))
    }

    # Expected factors are aggregated, so their order and grouping are free.
    cases <- list(
        list("recursive exhaustion", "12", 1L, "4", c("3" = 1L)),
        list("repeated prime", "36", 1L, "4", c("3" = 2L)),
        list("parent and child residuals", "60", 1L, "20", c("3" = 1L)),
        list("partial progress inside recursion", "8112", 2L, "169",
             c("2" = 4L, "3" = 1L)),
        list("before a split", "25", 1L, "25", integer(0)),
        list("ordinary partial progress", "1001", 2L, "143", c("7" = 1L)),
        list("complete recursive factorization", "12", 2L, "1",
             c("2" = 2L, "3" = 1L)),
        list("complete factorization", "35", 2L, "1", c("5" = 1L, "7" = 1L)),
        list("zero budget", "35", 0L, "35", integer(0)),
        list("unit input", "1", 1L, "1", integer(0))
    )
    failures <- character(0)
    count <- 0L
    check <- function(label, action) {
        count <<- count + 1L
        tryCatch(action(), error = function(e) {
            failures <<- c(failures, paste(label, conditionMessage(e), sep = ": "))
        })
    }

    for (multiplier in c(1L, 2L, 3L, 6L)) {
        for (seeded in c(FALSE, TRUE)) {
            seedFactors <- if (seeded) "11" else character(0)
            seedLengths <- if (seeded) 2L else integer(0)
            for (case in cases) {
                label <- sprintf("%s (multiplier=%d, seeded=%s)",
                                 case[[1L]], multiplier, seeded)
                check(label, function() {
                    result <- native$run_constrained_rho(
                        case[[2L]], case[[3L]], multiplier, seedFactors, seedLengths
                    )
                    verify(result, case[[2L]], multiplier, case[[4L]], case[[5L]],
                           seedFactors, seedLengths)
                })
            }

            check(sprintf("resume residual (multiplier=%d, seeded=%s)",
                          multiplier, seeded), function() {
                partial <- native$run_constrained_rho(
                    "8112", 2L, multiplier, seedFactors, seedLengths
                )
                complete <- native$run_constrained_rho(
                    partial$residual, 100L, multiplier,
                    partial$factors, partial$lengths
                )
                verify(complete, "8112", multiplier, "1",
                       c("2" = 4L, "3" = 1L, "13" = 2L), seedFactors, seedLengths)
            })
        }
    }

    if (length(failures)) {
        writeLines(failures, stderr())
        stop(sprintf("%d of %d native cases failed.", length(failures), count),
             call. = FALSE)
    }
    cat(sprintf("All %d native constrained Pollard rho cases passed.\n", count))
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
