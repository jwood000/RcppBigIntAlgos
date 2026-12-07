# Current-source native checks not reachable through the public API.
# Rscript --vanilla .github/development/test-arithmetic.R [source-root]
main <- function(root) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    include <- function(file) sprintf('#include %s',
        encodeString(file.path(root, file), quote = '"'))
    source <- readLines(file.path(root, "src/PrimeFactorUtils.cpp"))
    first <- grep("^std::size_t GetPower\\(", source)
    after <- grep("^void QuadraticSieveRecurse\\(", source)
    stopifnot(length(first) == 1L, length(after) == 1L, first < after)
    wrapper <- '
[[cpp11::register]]
cpp11::writable::strings perfect_power(std::string value) {
    mpz_class n(value);
    const auto exponent = GetPower(n);
    return {n.get_str(), std::to_string(exponent)};
}

[[cpp11::register]]
cpp11::writable::list constrained_rho(std::string value, int limit,
                                     int multiplier, bool seeded) {
    mpz_class n(value);
    std::vector<mpz_class> factors;
    std::vector<std::size_t> lengths;
    if (seeded) { factors.emplace_back(11); lengths.push_back(2); }
    PollardRhoWithConstraint(n, 1, factors, lengths, limit, multiplier);
    cpp11::writable::strings f(factors.size());
    cpp11::writable::integers e(lengths.size());
    for (std::size_t i = 0; i < factors.size(); ++i) {
        f[i] = factors[i].get_str(); e[i] = lengths[i];
    }
    using namespace cpp11::literals;
    return {"residual"_nm = n.get_str(), "factors"_nm = f, "powers"_nm = e};
}

[[cpp11::register]]
cpp11::writable::strings modular_roots(cpp11::strings values, cpp11::strings primes) {
    cpp11::writable::strings roots(values.size());
    for (R_xlen_t i = 0; i < values.size(); ++i) {
        mpz_class n{std::string(values[i])}, p{std::string(primes[i])}, r;
        TonelliShanksC(n, p, r);
        roots[i] = r.get_str();
    }
    return roots;
}
'
    code <- paste(c('#include <cpp11.hpp>', '#include <gmpxx.h>',
        '#include <numeric>', '#include <vector>',
        include("inst/include/Primes.h"), include("src/TonelliShanks.cpp"),
        source[seq.int(first, after - 1L)], wrapper), collapse = "\n")
    old <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(old)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = old), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX17")

    # Known prime exponents establish the maximal power independently of roots.
    powerCount <- 0L
    checkPower <- function(value, base, exponent) {
        actual <- native$perfect_power(as.character(value))
        stopifnot(identical(actual, c(as.character(base), as.character(exponent))),
                  gmp::as.bigz(actual[1L])^as.integer(actual[2L]) == value)
        powerCount <<- powerCount + 1L
    }
    for (base in c(2L, 6L, 1001L)) {
        base <- gmp::as.bigz(base)
        # Includes nested/composite exponents and the prime-table fallback.
        for (exponent in c(1L, 2L, 3L, 6L, 12L, 49L, 101L, 3989L, 4001L, 8002L))
            checkPower(base^exponent, base, exponent)
    }
    large <- gmp::as.bigz(2L) * gmp::as.bigz(3L)^250L
    for (exponent in c(2L, 3L, 6L)) checkPower(large^exponent, large, exponent)
    for (value in c(63L, 65L, 80L, 82L, 124L, 126L)) checkPower(value, value, 1L)
    checkPower(gmp::as.bigz(2)^1000L * gmp::as.bigz(3)^1001L,
               gmp::as.bigz(2)^1000L * gmp::as.bigz(3)^1001L, 1L)

    # Tiny budgets expose recursive residual loss that normal API calls hide.
    cases <- list(
        list("12", 1L, "4", c("3" = 1L)),
        list("36", 1L, "4", c("3" = 2L)),
        list("60", 1L, "20", c("3" = 1L)),
        list("8112", 2L, "169", c("2" = 4L, "3" = 1L)),
        list("25", 1L, "25", integer()),
        list("1001", 2L, "143", c("7" = 1L)),
        list("12", 2L, "1", c("2" = 2L, "3" = 1L)),
        list("35", 0L, "35", integer()),
        list("1", 1L, "1", integer())
    )
    rhoCount <- 0L
    for (multiplier in c(1L, 3L, 6L)) for (seeded in c(FALSE, TRUE)) {
        for (case in cases) {
            answer <- native$constrained_rho(case[[1L]], case[[2L]], multiplier, seeded)
            stopifnot(identical(answer$residual, case[[3L]]),
                      length(answer$factors) == length(answer$powers),
                      all(answer$powers > 0L),
                      all(gmp::isprime(gmp::as.bigz(answer$factors)) > 0L))
            if (seeded) stopifnot(answer$factors[1L] == "11", answer$powers[1L] == 2L)
            indices <- seq_along(answer$factors) > as.integer(seeded)
            actual <- if (any(indices)) tapply(answer$powers[indices],
                answer$factors[indices], sum) else integer()
            expected <- case[[4L]] * multiplier
            stopifnot(setequal(names(actual), names(expected)),
                      all(actual[names(expected)] == expected))
            product <- prod(gmp::as.bigz(answer$factors)^answer$powers)
            stopifnot(gmp::as.bigz(answer$residual)^multiplier * product ==
                gmp::as.bigz(case[[1L]])^multiplier * if (seeded) 121L else 1L)
            rhoCount <- rhoCount + 1L
        }
    }

    # All small nonzero quadratic residues, all odd prime classes mod 8, and large
    # high-2-adic moduli; either square root is valid, including unreduced inputs.
    primes <- (3L:257L)[gmp::isprime(gmp::as.bigz(3L:257L)) > 0L]
    values <- moduli <- character()
    for (p in primes) {
        squares <- seq_len((p - 1L) %/% 2L)^2L %% p
        values <- c(values, as.character(c(squares, squares + 17L * p)))
        moduli <- c(moduli, rep(as.character(p), 2L * length(squares)))
    }
    largePrimes <- c("39614081257132168796784618497",
        "3138550867693340381917894711603833208051177722232830099457",
        "19701003098197239606139520050071806902539869635232723333974146702122860885748605305707133127442457820457331798835201")
    for (p in largePrimes) {
        p <- gmp::as.bigz(p)
        stopifnot(gmp::isprime(p) > 0L)
        values <- c(values, as.character(gmp::as.bigz(c(1L, 11L, 123456789L))^2L + 17L*p))
        moduli <- c(moduli, rep(as.character(p), 3L))
    }
    roots <- gmp::as.bigz(native$modular_roots(values, moduli))
    stopifnot(all(roots^2L %% gmp::as.bigz(moduli) ==
                  gmp::as.bigz(values) %% gmp::as.bigz(moduli)),
              all(abs(roots) < gmp::as.bigz(moduli)))
    cat(sprintf("Passed %d perfect-power, %d constrained-rho, and %d modular-root cases.\n",
                powerCount, rhoCount, length(values)))
}
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
