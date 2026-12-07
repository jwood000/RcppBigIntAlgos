# Manual development checks; not invoked by R CMD check or CI.
# Rscript --vanilla .github/development/test-tonelli-shanks.R [source-root]
# The optional root permits comparison with the unoptimized checkout.

main <- function(root) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    source <- normalizePath(file.path(root, "src", "TonelliShanks.cpp"),
                            winslash = "/", mustWork = TRUE)
    stopifnot(sum(grepl("^void TonelliShanksC\\(", readLines(source))) == 1L)

    # Include the production helper unchanged. No copy of its implementation
    # or test-only entry point is added to the installed package.
    wrapper <- '
[[cpp11::register]]
cpp11::writable::strings run_tonelli_roots(
    cpp11::strings values, cpp11::strings moduli
) {
    if (values.size() != moduli.size()) {
        cpp11::stop("Mismatched Tonelli fixture vectors");
    }
    cpp11::writable::strings roots(values.size());
    mpz_class value, modulus, root;
    for (R_xlen_t i = 0; i < values.size(); ++i) {
        value = std::string(values[i]);
        modulus = std::string(moduli[i]);
        TonelliShanksC(value, modulus, root);
        roots[i] = root.get_str();
    }
    return roots;
}
'
    code <- paste(c('#include <cpp11.hpp>',
                    sprintf('#include %s', encodeString(source, quote = '"')),
                    wrapper), collapse = "\n")
    oldLibs <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(oldLibs)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = oldLibs), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX14")

    verify <- function(values, moduli, expected = NULL) {
        stopifnot(length(values) == length(moduli),
                  all(values > 0), all(moduli > 2),
                  all(gmp::isprime(moduli) > 0))
        actual <- gmp::as.bigz(native$run_tonelli_roots(
            as.character(values), as.character(moduli)
        ))
        # Congruence permits either signed representative. Exact fixtures
        # below additionally preserve the root selected by the old helper.
        stopifnot(all((actual * actual) %% moduli == values %% moduli),
                  all(abs(actual) < moduli))
        if (!is.null(expected)) stopifnot(identical(actual, expected))
        length(actual)
    }

    # Exhaust every nonzero quadratic residue for odd primes through 257.
    # Squaring 1..(p-1)/2 yields each residue exactly once. Repeat with inputs
    # greater than p to exercise reduction without changing the residue.
    smallPrimes <- (3L:257L)[gmp::isprime(gmp::as.bigz(3L:257L)) > 0L]
    stopifnot(identical(sort(unique(smallPrimes %% 8L)), c(1L, 3L, 5L, 7L)))
    values <- moduli <- integer(0)
    for (p in smallPrimes) {
        squares <- seq_len((p - 1L) %/% 2L)^2L %% p
        values <- c(values, squares, squares + 17L * p)
        moduli <- c(moduli, rep(p, 2L * length(squares)))
    }
    count <- verify(gmp::as.bigz(values), gmp::as.bigz(moduli))

    # Exact roots recorded from baseline 6ff4e51. These cover all odd residue
    # classes modulo 8 and 16-, 40-, and 101-digit prime moduli. The p=1 mod8
    # cases 73, 241, and 1009 need first nonresidues 5, 7, and 11 respectively.
    # Store whether the baseline selected seed or its opposite modulo p.
    moduli <- gmp::as.bigz(c(
        "3",
        "5",
        "7",
        "17",
        "41",
        "73",
        "97",
        "241",
        "1009",
        "1201",
        "1000000000000241",
        "1000000000000091",
        "1000000000000037",
        "1000000000000159",
        "1000000000000000000000000000000000000081",
        "1000000000000000000000000000000000000003",
        "1000000000000000000000000000000000000037",
        "1000000000000000000000000000000000000087",
        "10000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000002809",
        "10000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000267",
        "10000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000949",
        "10000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001983"
    ))
    seeds <- gmp::as.bigz(c(2L, rep(11L, 9L), rep(123456789L, 12L)))
    opposite <- c(
        TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE,
        TRUE, FALSE, FALSE, FALSE,
        FALSE, FALSE, TRUE, FALSE,
        FALSE, FALSE, TRUE, TRUE
    )
    expected <- seeds %% moduli
    expected[opposite] <- moduli[opposite] - expected[opposite]
    count <- count + verify(seeds^2L + 17L * moduli, moduli, expected)
    exactCount <- length(expected)

    # Additional exact roots from baseline 7001eaf. These multiword primes
    # have v2(p - 1) = 10, 16, and 32. Seed 1 exits without an update; the
    # other seeds require repeated updates, including searches reaching r - 1.
    highModuli <- gmp::as.bigz(c(
        "39614081257132168796784618497",
        "3138550867693340381917894711603833208051177722232830099457",
        "19701003098197239606139520050071806902539869635232723333974146702122860885748605305707133127442457820457331798835201"
    ))
    powers <- gmp::as.bigz(2L)^c(10L, 16L, 32L)
    stopifnot(all((highModuli - 1L) %% powers == 0L),
              all(((highModuli - 1L) %/% powers) %% 2L == 1L))
    moduli <- gmp::as.bigz(rep(as.character(highModuli), each = 3L))
    seeds <- gmp::as.bigz(rep(c(1L, 11L, 123456789L), 3L))
    opposite <- c(FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE)
    expected <- seeds
    expected[opposite] <- moduli[opposite] - expected[opposite]
    count <- count + verify(seeds^2L + 17L * moduli, moduli, expected)
    exactCount <- exactCount + length(expected)
    cat(sprintf("All %d native Tonelli-Shanks cases passed (%d exact baseline roots).\n",
                count, exactCount))
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
