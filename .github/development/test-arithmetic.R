# Current-source native checks not reachable through the public API.
# Rscript --vanilla .github/development/test-arithmetic.R [source-root]
main <- function(root) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    include <- function(file) sprintf('#include %s',
        encodeString(file.path(root, file), quote = '"'))
    source <- readLines(file.path(root, "src/PrimeFactorUtils.cpp"))
    first <- grep("^std::size_t GetPower\\(", source)
    after <- grep("^void QuadraticSieveRecurse\\(", source)
    end <- grep("^SEXP PrimeFactorizeHuge\\(", source)
    stopifnot(length(first) == 1L, length(after) == 1L, length(end) == 1L,
              first < after, after < end)
    divisor <- readLines(file.path(root, "src/DivisorsUtils.cpp"))
    divisorStart <- grep("^namespace \\{", divisor)
    divisorEnd <- grep("^} // namespace", divisor)
    stopifnot(length(divisorStart) == 1L, length(divisorEnd) == 1L,
              divisorStart < divisorEnd)
    # Control only the factoring algorithms: the current-source recursion and
    # ECM-to-QS handoff must preserve powers through two nested extractions.
    fixture <- '
namespace EcmFixture {
using Arithmetic::GetPower;
mpz_class primes[4], base, branch, outer;
int rhoCalls, curveCalls, sieveCalls;
void TrialDivision(mpz_class&, std::vector<mpz_class>&, std::vector<std::size_t>&) {}
void PollardRhoWithConstraint(mpz_class&, std::uint32_t,
    std::vector<mpz_class>&, std::vector<std::size_t>&, std::size_t, std::size_t) {
    ++rhoCalls;
}
std::vector<unsigned long> GenerateECMPrimes(std::size_t) { return {}; }
}
bool LenstraECM(const mpz_class& n, std::size_t, const std::vector<unsigned long>&,
               std::vector<mpz_class>& out, std::size_t&, std::size_t) {
    using namespace EcmFixture;
    ++curveCalls;
    if (n == base) return false;
    if (n == branch) { out[0] = base * base; out[1] = primes[2]; }
    else if (n == outer) { out[0] = branch * branch * branch; out[1] = primes[3]; }
    else cpp11::stop("Unexpected ECM input");
    if (out[0] * out[1] != n) cpp11::stop("Invalid controlled ECM split");
    return true;
}
namespace EcmFixture {
void QuadraticSieve(mpz_class& n, std::vector<mpz_class>& out, std::size_t, bool) {
    ++sieveCalls;
    if (n != base) cpp11::stop("Unexpected QS input");
    out[0] = primes[0]; out[1] = primes[1];
}
'
    wrapper <- '
[[cpp11::register]]
cpp11::writable::strings perfect_power(std::string value) {
    mpz_class n(value);
    const auto exponent = Arithmetic::GetPower(n);
    return {n.get_str(), std::to_string(exponent)};
}

[[cpp11::register]]
cpp11::writable::list constrained_rho(std::string value, int limit,
                                     int multiplier, bool seeded) {
    mpz_class n(value);
    std::vector<mpz_class> factors;
    std::vector<std::size_t> lengths;
    if (seeded) { factors.emplace_back(11); lengths.push_back(2); }
    Arithmetic::PollardRhoWithConstraint(n, 1, factors, lengths, limit, multiplier);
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

[[cpp11::register]]
bool ecm_handoff(int depth, int multiplier) {
    using namespace EcmFixture;
    mpz_class next("1000000000000");
    for (auto& p: primes) {
        mpz_nextprime(next.get_mpz_t(), next.get_mpz_t()); p = next;
    }
    base = primes[0] * primes[1];
    branch = base * base * primes[2];
    outer = branch * branch * branch * primes[3];
    mpz_class input = depth == 0 ? base : depth == 1 ? branch : outer;
    mpz_pow_ui(input.get_mpz_t(), input.get_mpz_t(), multiplier);
    mpz_class n = input, reconstructed = 1;
    std::vector<mpz_class> factors;
    std::vector<std::size_t> powers;
    rhoCalls = curveCalls = sieveCalls = 0;
    EcmFixture::QuadSieveHelper(n, factors, powers, 1, false, true, false);
    const int expected[3][4] = {{1, 1, 0, 0}, {2, 2, 1, 0}, {6, 6, 3, 1}};
    if (rhoCalls != 1 || curveCalls != depth + 1 || sieveCalls != 1 ||
        factors.size() != std::size_t(depth + 2) || powers.size() != factors.size())
        return false;
    for (std::size_t i = 0; i < factors.size(); ++i) {
        int j = 0;
        while (j < 4 && factors[i] != primes[j]) ++j;
        if (j == 4 || powers[i] != std::size_t(expected[depth][j] * multiplier))
            return false;
        mpz_class power;
        mpz_pow_ui(power.get_mpz_t(), factors[i].get_mpz_t(), powers[i]);
        reconstructed *= power;
    }
    return reconstructed == input;
}

[[cpp11::register]]
bool prime_shortcut(std::string value, bool skipRho, bool skipECM) {
    using namespace EcmFixture;
    mpz_class n(value);
    // Existing factors represent the small-prime prefix removed by trial division.
    std::vector<mpz_class> factors{2, 3};
    std::vector<std::size_t> powers{3, 2};
    rhoCalls = curveCalls = sieveCalls = 0;
    EcmFixture::QuadSieveHelper(n, factors, powers, 1, false, skipRho, skipECM);
    return n == 1 && rhoCalls == 0 && curveCalls == 0 && sieveCalls == 0 &&
        factors == std::vector<mpz_class>({2, 3, mpz_class(value)}) &&
        powers == std::vector<std::size_t>({3, 2, 1});
}

[[cpp11::register]]
cpp11::writable::doubles divisor_limits() {
    const std::uint64_t maxBits =
        (std::uint64_t(std::numeric_limits<int>::max()) / intSize - 2) * numb;
    return {double(maxBits), double(std::numeric_limits<std::size_t>::max()),
            double(R_XLEN_T_MAX), double(intSize)};
}
[[cpp11::register]]
bool divisor_element(double bits) {
    CheckDivisorElementSize(static_cast<std::size_t>(bits)); return true;
}
[[cpp11::register]]
double divisor_output(double payload, int copies) {
    return CheckedDivisorOutputSize(static_cast<std::uint64_t>(payload), copies);
}
'
    code <- paste(c('#include <cpp11.hpp>', '#include <gmpxx.h>',
        '#include <numeric>', '#include <vector>',
        include("inst/include/Primes.h"), include("src/TonelliShanks.cpp"),
        include("inst/include/LenstraECM.h"), include("inst/include/StatsUtils.h"),
        include("inst/include/CppConvert/Constants.h"),
        divisor[seq.int(divisorStart, divisorEnd)],
        source[grep("^constexpr std::size_t POLLARD_RHO_REPS", source)],
        'namespace Arithmetic {', source[seq.int(first, after - 1L)], '}', fixture,
        source[seq.int(after, end - 1L)], '}', wrapper), collapse = "\n")
    old <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(old)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = old), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX17")

    # Synthetic sizes exercise the production guards without huge allocations.
    limits <- native$divisor_limits()
    maxBits <- limits[1L]; maxBytes <- min(limits[2:3]); header <- limits[4L]
    rejects <- function(expr) stopifnot(identical(
        tryCatch({ force(expr); NULL }, error = conditionMessage),
        "The divisor result is too large to represent"))
    for (bits in c(1, 8 * header, 8 * header + 1, min(maxBits, limits[2L])))
        stopifnot(native$divisor_element(bits))
    if (maxBits < limits[2L]) rejects(native$divisor_element(maxBits + 1))
    for (copies in 1:2) {
        payload <- floor((maxBytes - header) / copies)
        for (delta in c(-1, 0)) stopifnot(native$divisor_output(payload + delta, copies) ==
            header + copies * (payload + delta))
        rejects(native$divisor_output(payload + 1, copies))
    }
    if (maxBytes > 2^32 + header)
        stopifnot(native$divisor_output(2^32, 1L) == 2^32 + header)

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

    for (depth in 0:2) for (multiplier in c(1L, 3L, 6L))
        stopifnot(native$ecm_handoff(depth, multiplier))

    for (exponent in c(127L, 521L)) for (skipRho in c(FALSE, TRUE)) {
        for (skipECM in c(FALSE, TRUE))
            stopifnot(native$prime_shortcut(as.character(gmp::as.bigz(2)^exponent - 1L),
                                           skipRho, skipECM))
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
    cat(sprintf("Passed divisor-size boundaries, %d perfect-power, %d constrained-rho, 9 ECM handoff, 8 prime shortcut, and %d modular-root cases.\n",
                powerCount, rhoCount, length(values)))
}
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
