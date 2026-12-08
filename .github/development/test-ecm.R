# Current-source ECM regressions; manual only, excluded from package archives.
# Rscript --vanilla .github/development/test-ecm.R [source-root]
main <- function(root) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    source <- readLines(file.path(root, "src", "LenstraECM.cpp"))
    locate <- function(pattern) {
        i <- grep(pattern, source)
        stopifnot(length(i) == 1L)
        i
    }
    innerStart <- locate("^void InnerLoop\\(")
    scheduleStart <- locate("^void SetThreadsIters\\(")
    multiplyStart <- locate("^void ecm_multiply\\(")
    inner <- source[seq.int(innerStart, scheduleStart - 1L)]
    narrow <- sub("unsigned long int s =", "std::uint32_t s =", inner, fixed = TRUE)
    stopifnot(!identical(inner, narrow))
    captureInner <- function(lines) gsub("ecm_multiply(", "CaptureMultiply(", lines, fixed = TRUE)
    support <- '
namespace scheduled {
struct Call { std::size_t begin, end; int worker; mpz_class exponent; };
std::vector<Call> calls;
std::vector<std::pair<std::size_t, unsigned long>> successes;
std::mutex mutex;
void CaptureInnerLoop(std::size_t begin, std::size_t end, const mpz_class& k,
               mpz_class& factor, const mpz_class&, std::vector<char>& result, int worker) {
    { std::lock_guard<std::mutex> guard(mutex); calls.push_back({begin, end, worker, k}); }
    result[worker] = 0;
    for (const auto& hit : successes) if (begin <= hit.first && hit.first < end) {
        factor = hit.second; result[worker] = 1; return;
    }
}
'
    curveCapture <- '
std::vector<mpz_class> curve;
void CaptureMultiply(const mpz_class&, const mpz_class& x, const mpz_class& z,
                     const mpz_class& c1, const mpz_class& c2, mpz_class&, mpz_class&,
                     const mpz_class&, mpz_class&, mpz_class&, mpz_class&, mpz_class&,
                     mpz_class& q1, mpz_class& q2) {
    curve = {x, z, c1, c2};
    q1 = q2 = 1;
}
namespace symbolic {
void SymbolicAdd(const mpz_class& x1, const mpz_class& x2,
             const mpz_class& y1, const mpz_class& y2,
             const mpz_class&, const mpz_class&, const mpz_class&,
             mpz_class& t1, mpz_class& t2, mpz_class&, mpz_class&) {
    t1 = x1 + y1; t2 = x2 + y2;
}
void SymbolicDouble(const mpz_class& x1, const mpz_class& x2,
                const mpz_class&, const mpz_class&, const mpz_class&,
                mpz_class& t1, mpz_class& t2, mpz_class&, mpz_class&) {
    t1 = 2 * x1; t2 = 2 * x2;
}
'
    wrapper <- '
[[cpp11::register]]
void check_ecm_tables(cpp11::integers bounds) {
    for (int stages = 0; stages < bounds.size(); ++stages) {
        const auto primes = GenerateECMPrimes(stages);
        std::vector<unsigned long> expected;
        if (stages) {
            mpz_class prime = 2;
            while (prime < bounds[stages - 1]) {
                expected.push_back(prime.get_ui());
                mpz_nextprime(prime.get_mpz_t(), prime.get_mpz_t());
            }
            expected.push_back(prime.get_ui()); // Inclusive lookahead sentinel.
        }
        if (primes != expected) cpp11::stop("Incorrect bounded prime table");
        scheduled::calls.clear(); scheduled::successes.clear();
        std::vector<mpz_class> factors(2);
        std::size_t curves = 0;
        scheduled::LenstraECM(mpz_class(1155), stages, primes, factors, curves, 1);
        if (scheduled::calls.size() != static_cast<std::size_t>(stages))
            cpp11::stop("Incorrect stage count");
        for (int stage = 0; stage < stages; ++stage) {
            mpz_class exponent = 1;
            // Integer prime powers are independent of production log/pow rounding.
            for (auto prime : expected) {
                if (prime >= static_cast<unsigned long>(bounds[stage])) break;
                unsigned long power = prime;
                while (power <= static_cast<unsigned long>(bounds[stage]) / prime) power *= prime;
                exponent *= power;
            }
            if (scheduled::calls[stage].exponent != exponent)
                cpp11::stop("Incorrect stage exponent");
        }
    }
}

[[cpp11::register]]
int check_ecm_worker_limits() {
    const std::size_t largest = std::numeric_limits<std::size_t>::max();
    const std::size_t intMax = std::numeric_limits<int>::max();
    struct Expected { int available; std::size_t workers, chunk; };
    const Expected cases[] = {{-1, 0, 0}, {0, 0, 0}, {1, 1, 1}, {5, 1, 5},
        {9, 1, 9}, {10, 2, 5}, {39, 2, 20}, {40, 3, 14}, {140, 4, 35},
        {141, 4, 36}, {28657, 54, 531}, {75025, 87, 863}};
    int checked = 0;
    for (const auto& expected : cases) {
        // Only calculate schedules for huge requests; never launch these pools.
        for (std::size_t requested : {std::size_t{65536}, intMax,
                largest / 2 + 1, largest - 1, largest}) {
            std::size_t workers = largest, chunk = largest;
            SetThreadsIters(expected.available, requested, workers, chunk);
            if (workers != expected.workers || chunk != expected.chunk)
                cpp11::stop("Oversized ECM worker request changed the schedule");
            ++checked;
        }
        std::size_t workers = largest, chunk = largest;
        SetThreadsIters(expected.available, 0, workers, chunk);
        if (workers != (expected.available > 0 ? 1u : 0u) ||
            chunk != static_cast<std::size_t>(std::max(0, std::min(expected.available, 70))))
            cpp11::stop("Native zero-worker request was not normalized");
        ++checked;
    }
    // Cover the full signed section range without narrowing a worker product.
    for (std::size_t requested : {intMax, largest}) {
        std::size_t workers = 0, chunk = 0;
        SetThreadsIters(std::numeric_limits<int>::max(), requested, workers, chunk);
        if (workers != 14655 || chunk != 146536)
            cpp11::stop("Large section schedule overflowed");
        ++checked;
    }
    return checked;
}

[[cpp11::register]]
cpp11::writable::list check_ecm_schedule(int stages, int workers,
    cpp11::integers seeds, cpp11::integers divisors) {
    scheduled::calls.clear(); scheduled::successes.clear();
    for (R_xlen_t i = 0; i < seeds.size(); ++i)
        scheduled::successes.emplace_back(seeds[i], divisors[i]);
    std::vector<mpz_class> factors = {17, 19};
    std::size_t curves = 0;
    const bool found = scheduled::LenstraECM(mpz_class(1155), stages,
        GenerateECMPrimes(stages), factors, curves, workers);
    std::sort(scheduled::calls.begin(), scheduled::calls.end(),
        [](const scheduled::Call& a, const scheduled::Call& b) { return a.begin < b.begin; });
    cpp11::writable::integers begin(scheduled::calls.size()), end(begin.size()), ids(begin.size());
    for (std::size_t i = 0; i < scheduled::calls.size(); ++i) {
        begin[i] = scheduled::calls[i].begin; end[i] = scheduled::calls[i].end;
        ids[i] = scheduled::calls[i].worker;
    }
    using namespace cpp11::literals;
    return {"found"_nm = found, "begin"_nm = begin, "end"_nm = end, "workers"_nm = ids,
            "factors"_nm = cpp11::writable::strings({factors[0].get_str(), factors[1].get_str()})};
}

[[cpp11::register]]
cpp11::writable::strings check_ecm_seed(int seed, bool narrow) {
    curve.clear();
    mpz_class factor;
    std::vector<char> result(1);
    if (narrow) narrow_seed::InnerLoop(seed, seed + 1, mpz_class(210), factor, mpz_class(1000003), result, 0);
    else native_seed::InnerLoop(seed, seed + 1, mpz_class(210), factor, mpz_class(1000003), result, 0);
    if (curve.size() != 4 || result[0]) cpp11::stop("Seed capture failed");
    return {curve[0].get_str(), curve[1].get_str(), curve[2].get_str(), curve[3].get_str()};
}

[[cpp11::register]]
void check_ecm_bits(std::string scalar) {
    const mpz_class k(scalar), z1 = 1, z2 = 2, c = 0, n = 1000003;
    mpz_class x1 = z1, x2 = z2, t1, t2, t3, t4, q1, q2;
    symbolic::ecm_multiply(k, z1, z2, c, c, x1, x2, n, t1, t2, t3, t4, q1, q2);
    if (q1 != k || q2 != 2 * k || x1 != k + 1 || x2 != 2 * (k + 1))
        cpp11::stop("Incorrect scalar traversal");
}

[[cpp11::register]]
cpp11::writable::strings check_ecm_add(cpp11::strings values) {
    mpz_class t1, t2, t3, t4;
    cpp11::writable::strings result(2 * (values.size() / 7));
    for (R_xlen_t i = 0; i < values.size(); i += 7) {
        std::vector<mpz_class> v;
        for (int j = 0; j < 7; ++j) v.emplace_back(std::string(values[i + j]));
        ecm_add(v[0], v[1], v[2], v[3], v[4], v[5], v[6], t1, t2, t3, t4);
        result[2 * (i / 7)] = t1.get_str(); result[2 * (i / 7) + 1] = t2.get_str();
    }
    return result;
}

[[cpp11::register]]
bool check_ecm_factor(std::string input, int workers) {
    const mpz_class n(input);
    std::vector<mpz_class> factors(2);
    std::size_t curves = 0;
    const bool found = LenstraECM(n, 8, GenerateECMPrimes(8), factors, curves, workers);
    if (found && (factors[0] <= 1 || factors[1] <= 1 || factors[0] * factors[1] != n))
        cpp11::stop("Invalid ECM factors");
    return found;
}
'
    code <- paste(c('#include <cpp11.hpp>', '#include <cstdint>', '#include <functional>',
        '#include <mutex>', '#include <limits>', source, support,
        gsub('InnerLoop', 'CaptureInnerLoop', source[seq.int(scheduleStart, length(source))], fixed = TRUE), '}',
        curveCapture, gsub('ecm_double(', 'SymbolicDouble(',
            gsub('ecm_add(', 'SymbolicAdd(', source[seq.int(multiplyStart, innerStart - 1L)],
                 fixed = TRUE), fixed = TRUE), '}',
        'namespace native_seed {', captureInner(inner), '}',
        'namespace narrow_seed {', captureInner(narrow), '}', wrapper), collapse = "\n")
    oldLibs <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(oldLibs)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = oldLibs), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp -pthread"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX17")

    bounds <- c(8L, 13L, 21L, 34L, 55L, 89L, 144L, 233L, 377L, 610L,
                987L, 1597L, 2584L, 4181L, 6765L, 10946L, 17711L, 28657L, 46368L, 75025L)
    native$check_ecm_tables(bounds) # All 0..19 stages, including prime-valued bounds.
    workerLimits <- native$check_ecm_worker_limits()
    schedules <- 0L
    checkSchedule <- function(stages, workers, seeds = integer(), divisors = integer(),
                              factor = NULL, end = bounds[stages + 1L]) {
        answer <- native$check_ecm_schedule(stages, workers, seeds, divisors)
        stopifnot(identical(answer$found, !is.null(factor)),
            identical(answer$factors, if (is.null(factor)) c("17", "19") else
                as.character(c(factor, 1155L %/% factor))))
        if (stages == 0L) stopifnot(!length(answer$begin)) else {
            stopifnot(answer$begin[1L] == 8L, max(answer$end) == end,
                all(answer$begin < answer$end),
                identical(head(answer$end, -1L), tail(answer$begin, -1L)),
                all(answer$workers >= 0L & answer$workers < max(1L, workers)),
                all(answer$end <= bounds[findInterval(answer$begin, bounds) + 1L]))
        }
        schedules <<- schedules + 1L
    }
    for (workers in c(1L, 2L, 8L)) {
        for (stages in c(0L, 1L, 4L, 8L, 11L, 19L)) checkSchedule(stages, workers)
        checkSchedule(2L, workers, 9L, 3L, 3L, 13L)
        checkSchedule(4L, workers, 55L, 7L) # Exclusive final stage bound.
    }
    checkSchedule(8L, 2L, 249L, 3L, 3L, 373L) # Stop before serial tail.
    checkSchedule(9L, 2L, c(393L, 463L), c(3L, 5L), 5L, 517L)
    checkSchedule(11L, 8L, c(1003L, 1213L, 1493L), c(3L, 5L, 11L), 11L, 1547L)
    checkSchedule(19L, 8L, 46384L, 3L, 3L, 46928L)
    checkSchedule(9L, 2L, 580L, 11L, 11L, 610L) # Clipped final batch.
    # These finite stages cap huge requests to at most four actual workers.
    for (workers in c(0L, 65536L, .Machine$integer.max))
        for (stages in c(0L, 1L, 4L, 8L)) checkSchedule(stages, workers)

    # Capture actual production setup with native and forced-32-bit seeds.
    # GMP arithmetic supplies the oracle. This is not a Windows ABI build.
    seeds <- c(8L, 46368L, 65535L, 65536L, 65537L, 75023L, 75024L)
    for (seed in seeds) {
        s <- gmp::as.bigz(seed); n <- gmp::as.bigz(1000003)
        u <- s^2L - 5L; v <- 4L * s; x <- u^3L; z <- v^3L
        expected <- as.character(c(x, z, ((v - u)^3L * (3L * u + v)) %% n,
                                   (4L * x * v) %% n))
        for (narrow in c(FALSE, TRUE))
            stopifnot(identical(native$check_ecm_seed(seed, narrow), expected))
    }
    # Symbolic addition/doubling checks the production bit loop independently.
    two <- gmp::as.bigz(2)
    scalars <- as.character(1:32)
    for (bit in c(31L, 32L, 63L, 64L, 127L, 65000L))
        scalars <- c(scalars, as.character(two^bit + (-1L:1L)))
    for (scalar in scalars) native$check_ecm_bits(scalar)
    # Reuse the same scratch across changing signs and 100–300 digit inputs.
    additions <- list(gmp::as.bigz(c(7, 7, 11, 11, 0, 0, 1000003)))
    for (bits in c(334L, 665L, 1000L)) {
        big <- two^bits
        additions <- c(additions, list(c(big - 17L, big %/% 3L, -big + 29L,
            big %/% 5L, big %/% 7L, -big %/% 11L, big + 267L)))
    }
    additions <- c(additions, rev(additions))
    expected <- unlist(lapply(additions, function(v) {
        a <- (v[1L] - v[2L]) * (v[3L] + v[4L])
        b <- (v[1L] + v[2L]) * (v[3L] - v[4L])
        as.character(c((v[6L] * (a + b)^2L) %% v[7L], (v[5L] * (a - b)^2L) %% v[7L]))
    }), use.names = FALSE)
    stopifnot(identical(native$check_ecm_add(unlist(lapply(additions, as.character),
        use.names = FALSE)), expected))
    inputs <- c("1022117", "1000036000099", "1000000000100000000002379", "1000003")
    for (input in inputs) for (workers in c(1L, 2L, 8L))
        stopifnot(identical(native$check_ecm_factor(input, workers), input != "1000003"))
    cat(sprintf(paste0("Passed 20 prime tables, 190 stage exponents, %d worker limits, %d schedules, ",
                       "%d native/simulated32 seeds, %d scalar traversals, 8 additions, and 12 factorizations.\n"),
                workerLimits, schedules, 2L * length(seeds), length(scalars)))
}
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
