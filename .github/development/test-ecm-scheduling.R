# Manual development checks; not invoked by R CMD check or CI.
# Rscript --vanilla .github/development/test-ecm-scheduling.R [source-root]

main <- function(root) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    source <- readLines(file.path(root, "src", "LenstraECM.cpp"))
    first <- grep("^void SetThreadsIters\\(", source)
    entry <- grep("^bool LenstraECM\\(", source)
    last <- grep("^    return factor_found;$", source)
    constants <- grep("^constexpr std::size_t (maxIterPerThrd|minIterPerThrd) =",
                      source, value = TRUE)
    stopifnot(length(first) == 1L, length(entry) == 1L, length(last) == 1L,
              first < entry, entry < last, source[last + 1L] == "}",
              length(constants) == 2L)
    helper <- source[seq.int(first, last + 1L)]
    # Compile the production scheduler unchanged. Only curve evaluation is
    # replaced: fixed seeds return known divisors, with no curve arithmetic.
    support <- '
struct CurveCall { std::size_t begin, end; int worker; };
std::vector<CurveCall> calls;
std::vector<std::pair<std::size_t, unsigned long>> successes;
std::mutex calls_mutex;
void InnerLoop(std::size_t begin, std::size_t end, const mpz_class&,
               mpz_class& factor, const mpz_class&, std::vector<char>& result,
               int worker) {
    {
        std::lock_guard<std::mutex> guard(calls_mutex);
        calls.push_back({begin, end, worker});
    }
    result[worker] = 0;
    for (const auto& hit : successes) {
        if (begin <= hit.first && hit.first < end) {
            factor = hit.second;
            result[worker] = 1;
            return;
        }
    }
}
'
    wrapper <- '
[[cpp11::register]]
cpp11::writable::list run_ecm_schedule(int stages, int workers,
    cpp11::integers seeds, cpp11::integers divisors) {
    if (stages < 0 || stages > 19 || workers < 1 || workers > 8 ||
        seeds.size() != divisors.size())
        throw std::runtime_error("Invalid scheduling fixture");
    calls.clear();
    successes.clear();
    const mpz_class n = 1155; // 3 * 5 * 7 * 11: controlled splits are genuine.
    for (R_xlen_t i = 0; i < seeds.size(); ++i) {
        if (seeds[i] < 0 || divisors[i] <= 1 || divisors[i] >= 1155 ||
            1155 % divisors[i] != 0)
            throw std::runtime_error("Invalid success fixture");
        successes.emplace_back(seeds[i], divisors[i]);
    }
    std::sort(successes.begin(), successes.end());
    unsigned long bound = 8, next = 13;
    for (int i = 1; i < stages; ++i) {
        const auto previous = next;
        next += bound;
        bound = previous;
    }
    std::vector<unsigned long> primes;
    mpz_class prime = 2;
    while (prime < bound) {
        primes.push_back(prime.get_ui());
        mpz_nextprime(prime.get_mpz_t(), prime.get_mpz_t());
    }
    primes.push_back(prime.get_ui()); // Sentinel beyond the final B1.
    std::vector<mpz_class> factors = {17, 19};
    std::size_t curves = 0;
    const bool found = LenstraECM(n, stages, primes, factors, curves, workers);
    // LenstraECM joins every thread before returning. Ordering by seed removes
    // nondeterministic worker completion order from the assertions.
    std::sort(calls.begin(), calls.end(), [](const CurveCall& a, const CurveCall& b) {
        return a.begin < b.begin;
    });
    cpp11::writable::integers starts(calls.size()), ends(calls.size()), ids(calls.size());
    for (std::size_t i = 0; i < calls.size(); ++i) {
        starts[i] = calls[i].begin;
        ends[i] = calls[i].end;
        ids[i] = calls[i].worker;
    }
    using namespace cpp11::literals;
    return {"found"_nm = found, "starts"_nm = starts, "ends"_nm = ends,
            "workers"_nm = ids, "curves"_nm = static_cast<int>(curves),
            "factors"_nm = cpp11::writable::strings({factors[0].get_str(), factors[1].get_str()})};
}
'
    code <- paste(c('#include <cpp11.hpp>', '#include <gmpxx.h>',
                    '#include <algorithm>', '#include <cmath>', '#include <functional>',
                    '#include <mutex>',
                    '#include <stdexcept>', '#include <thread>', '#include <utility>',
                    '#include <vector>', constants, support, helper, wrapper),
                  collapse = "\n")
    oldLibs <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(oldLibs)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = oldLibs), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX14")

    # Production CurveLookup permits at most 19 stages. Fixed stage boundaries
    # give an oracle independent of the worker/chunk selection heuristic.
    bounds <- c(8L, 13L, 21L, 34L, 55L, 89L, 144L, 233L, 377L, 610L,
                987L, 1597L, 2584L, 4181L, 6765L, 10946L, 17711L,
                28657L, 46368L, 75025L)
    passed <- 0L
    failures <- character(0)
    check <- function(label, stages, workers, seeds = integer(0),
                      divisors = integer(0), factor = NULL,
                      stopAt = bounds[stages + 1L], coverage = TRUE, curves = NULL) {
        error <- tryCatch({
            answer <- native$run_ecm_schedule(stages, workers, seeds, divisors)
            stopifnot(identical(answer$found, !is.null(factor)))
            expected <- if (is.null(factor)) c("17", "19") else
                as.character(c(factor, 1155L %/% factor))
            stopifnot(identical(answer$factors, expected))
            if (!is.null(curves)) stopifnot(answer$curves == curves)
            if (stages == 0L) {
                stopifnot(length(answer$starts) == 0L, answer$curves == 0L)
            } else {
                # Stop checks intentionally precede range coverage, separately
                # detecting dispatch after a successful batch on old source.
                stopifnot(max(answer$ends) == stopAt,
                          all(answer$starts < answer$ends),
                          all(answer$workers >= 0L & answer$workers < workers))
                if (coverage) {
                    stopifnot(answer$starts[1L] == 8L,
                              identical(head(answer$ends, -1L), tail(answer$starts, -1L)))
                    stage <- findInterval(answer$starts, bounds)
                    stopifnot(all(stage <= stages),
                              all(answer$ends <= bounds[stage + 1L]))
                }
            }
            NULL
        }, error = function(e) conditionMessage(e))
        if (is.null(error)) passed <<- passed + 1L else
            failures <<- c(failures, paste(label, error, sep = ": "))
    }
    for (workers in c(1L, 2L, 8L)) {
        check(paste("zero stages", workers), 0L, workers)
        for (stages in c(1L, 4L, 8L, 11L, 19L)) {
            check(paste("complete ranges", stages, workers), stages, workers)
        }
        check(paste("serial success", workers), 2L, workers,
              9L, 3L, factor = 3L, stopAt = 13L)
        # A success exactly at the stage end must never be evaluated.
        check(paste("exclusive final bound", workers), 4L, workers, 55L, 7L)
    }
    check("stop before serial tail", 8L, 2L, 249L, 3L,
          factor = 3L, stopAt = 373L, coverage = FALSE, curves = 373L)
    check("stop before another parallel batch", 9L, 2L, 393L, 3L,
          factor = 3L, stopAt = 517L, coverage = FALSE, curves = 517L)
    check("stop with eight workers", 11L, 8L, 1003L, 3L,
          factor = 3L, stopAt = 1547L, coverage = FALSE, curves = 1547L)
    check("stop at largest public stage", 19L, 8L, 46384L, 3L,
          factor = 3L, stopAt = 46928L, coverage = FALSE, curves = 46928L)
    check("success in clipped final batch", 9L, 2L, 580L, 11L,
          factor = 11L, stopAt = 610L, curves = 610L)
    check("last successful worker of two", 9L, 2L, c(393L, 463L), c(3L, 5L),
          factor = 5L, stopAt = 517L, coverage = FALSE, curves = 517L)
    check("last successful worker of eight", 11L, 8L,
          c(1003L, 1213L, 1493L), c(3L, 5L, 11L),
          factor = 11L, stopAt = 1547L, coverage = FALSE, curves = 1547L)
    cat(sprintf("ECM scheduling: %d passed, %d failed.\n", passed, length(failures)))
    if (length(failures)) stop(paste(failures, collapse = "\n"), call. = FALSE)
}
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
