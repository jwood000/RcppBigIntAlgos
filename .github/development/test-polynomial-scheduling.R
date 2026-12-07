# Current-source native checks; manual only, excluded from package archives/CI.
# Rscript --vanilla .github/development/test-polynomial-scheduling.R [source-root]
main <- function(root) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    source <- readLines(file.path(root, "src", "Polynomial.cpp"))
    first <- grep("^void SetThreadsPolys\\(", source)
    after <- grep("^void Polynomial::FactorParallel\\(", source)
    minimum <- grep("^constexpr std::size_t MinPolysPerThrd =", source, value = TRUE)
    stopifnot(length(first) == 1L, length(after) == 1L, after > first,
              length(minimum) == 1L,
              source[first - 1L] == "template <typename typeTimeDiff>")
    helper <- source[seq.int(first - 1L, after - 1L)]
    stopifnot(any(grepl("const double estimatedPolys =", helper, fixed = TRUE)))
    stats <- normalizePath(file.path(root, "inst", "include", "StatsUtils.h"))
    wrapper <- '
std::size_t parse_count(const std::string& text) {
    const auto limit = std::numeric_limits<std::size_t>::max();
    if (text == "max") return limit;
    if (text == "max-1") return limit - 1;
    const auto value = std::stoull(text);
    if (value > limit) throw std::runtime_error("test count exceeds size_t");
    return static_cast<std::size_t>(value);
}
[[cpp11::register]]
cpp11::writable::list run_polynomial_schedule(
    std::string current, std::string target, std::string workers,
    std::string processed, std::string elapsed, std::string clock
) {
    const auto currLim = parse_count(current), threshold = parse_count(target);
    const auto maximum = parse_count(workers), nPolys = parse_count(processed);
    std::size_t nThreads = 17, polysPerThread = 23; // Fallback must clear both.
    std::fenv_t oldEnvironment;
    std::fegetenv(&oldEnvironment);
    std::feclearexcept(FE_ALL_EXCEPT);
    if (clock == "seconds") {
        const double seconds = elapsed == "denorm_min" ?
            std::numeric_limits<double>::denorm_min() : elapsed == "double_max" ?
            std::numeric_limits<double>::max() : std::stod(elapsed);
        SetThreadsPolys(currLim, threshold, nThreads, maximum,
            polysPerThread, nPolys, std::chrono::duration<double>(seconds));
    } else {
        using Rep = std::chrono::nanoseconds::rep;
        const auto ticks = elapsed == "max" ? std::numeric_limits<Rep>::max() :
            std::stoll(elapsed);
        if (clock == "nanoseconds")
            SetThreadsPolys(currLim, threshold, nThreads, maximum,
                polysPerThread, nPolys, std::chrono::nanoseconds(ticks));
        else if (clock == "coarse")
            SetThreadsPolys(currLim, threshold, nThreads, maximum,
                polysPerThread, nPolys, std::chrono::duration<Rep, std::ratio<3, 2>>(ticks));
        else if (clock == "fine")
            SetThreadsPolys(currLim, threshold, nThreads, maximum,
                polysPerThread, nPolys, std::chrono::duration<Rep, std::atto>(ticks));
        else throw std::runtime_error("unknown test clock");
    }
    const int invalid = std::fetestexcept(FE_INVALID | FE_DIVBYZERO);
    std::fesetenv(&oldEnvironment);
    const bool bounded = nThreads <= maximum &&
        ((nThreads == 0 && polysPerThread == 0) ||
         (nThreads >= 2 && polysPerThread > 0 &&
          polysPerThread <= std::numeric_limits<std::size_t>::max() / nThreads));
    using namespace cpp11::literals;
    return {"threads"_nm = std::to_string(nThreads),
            "polys"_nm = std::to_string(polysPerThread),
            "bounded"_nm = bounded, "invalid"_nm = invalid};
}
'
    code <- paste(c('#include <cpp11.hpp>', '#include <algorithm>',
        '#include <chrono>', '#include <cmath>', '#include <cfenv>',
        '#include <limits>', '#include <stdexcept>', '#include <string>',
        sprintf('#include %s', encodeString(stats, quote = '"')),
        minimum, helper, wrapper), collapse = "\n")
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX17")
    count <- 0L
    check <- function(label, current = 500L, target = 2000L, workers = 8L,
                      processed = 1000L, elapsed = "1", clock = "seconds",
                      threads = "0", polys = "0") {
        asCount <- function(x) format(x, scientific = FALSE, trim = TRUE)
        result <- native$run_polynomial_schedule(asCount(current), asCount(target),
            asCount(workers), asCount(processed), elapsed, clock)
        if (result$invalid != 0L || !isTRUE(result$bounded) ||
            !identical(result$threads, threads) ||
            (!is.na(polys) && !identical(result$polys, polys))) stop(label)
        count <<- count + 1L
    }
    check("uncapped batch", threads = "8", polys = "127")
    check("15-second cap", elapsed = "20", threads = "8", polys = "93")
    check("30-second cap", elapsed = "60", threads = "8", polys = "62")
    check("worker limit", workers = 2L, threads = "2", polys = "509")
    check("no relations yet", current = 0L, processed = 40L, threads = "8", polys = "150")
    check("useful near-target batch", current = 1999L, processed = 1000000L,
          threads = "8", polys = "45")
    check("too little remaining work", current = 1900L)
    check("only one useful worker", current = 1750L)
    check("target reached", current = 2000L)
    check("target exceeded", current = 2010L)
    check("zero target", current = 0L, target = 0L)
    check("maximum counts reached", current = "max", target = "max")
    check("rounded completion", current = "max-1", target = "max")
    check("no processed polynomials", processed = 0L)
    for (workers in 0:1) check("insufficient workers", workers = workers)
    for (elapsed in c("0", "-1", "Inf", "NaN", "double_max", "denorm_min"))
        check(paste("invalid/scaled elapsed time", elapsed), elapsed = elapsed)
    check("maximum integral duration", elapsed = "max", clock = "nanoseconds")
    check("coarse clock", elapsed = "1000", clock = "coarse", threads = "8", polys = "2")
    check("huge coarse clock", elapsed = "8000000000000000000", clock = "coarse")
    check("fine clock", elapsed = "1", clock = "fine", threads = "8", polys = "127")
    check("estimate outside size_t", processed = "max")
    check("large safe estimate", current = 1999L, processed = "max",
          threads = "8", polys = NA_character_)
    check("large estimate/tiny time", current = 1999L, processed = "max",
          elapsed = "1e-200", threads = "8", polys = NA_character_)
    check("large integral one-polynomial budget", processed = 1000000000L,
          elapsed = "2000000000000000000", clock = "nanoseconds", threads = "8", polys = "1")
    check("below one-polynomial limit", elapsed = "3749", threads = "8", polys = "1")
    check("exact one-polynomial limit", elapsed = "3750", threads = "8", polys = "1")
    check("above one-polynomial limit", elapsed = "3751")
    check("below 15-second boundary", current = 1500L, elapsed = "99", threads = "3", polys = "50")
    check("exact 15-second boundary", current = 1500L, elapsed = "100", threads = "3", polys = "50")
    check("above 15-second boundary", current = 1500L, elapsed = "100.0000001", threads = "3", polys = "49")
    check("below 30-second boundary", current = 1500L, elapsed = "199", threads = "3", polys = "25")
    check("exact 30-second boundary", current = 1500L, elapsed = "200", threads = "3", polys = "25")
    check("above 30-second boundary", current = 1500L, elapsed = "200.0000001", threads = "3", polys = "49")
    cat(sprintf("Passed %d current-source polynomial scheduling cases.\n", count))
}
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
