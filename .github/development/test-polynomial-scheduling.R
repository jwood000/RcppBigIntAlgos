# Manual development checks; not invoked by R CMD check or CI.
# Rscript --vanilla .github/development/test-polynomial-scheduling.R [source-root]
# To inspect the old implementation without performing its invalid conversion:
# Rscript --vanilla .github/development/test-polynomial-scheduling.R /path/to/baseline --checked-baseline

main <- function(root, checkedBaseline) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    source <- readLines(file.path(root, "src", "Polynomial.cpp"))
    first <- grep("^void SetThreadsPolys\\(", source)
    after <- grep("^void Polynomial::FactorParallel\\(", source)
    minimum <- grep("^constexpr std::size_t MinPolysPerThrd =", source,
                    value = TRUE)
    stopifnot(length(first) == 1L, length(after) == 1L, after > first,
              length(minimum) == 1L,
              source[first - 1L] == "template <typename typeTimeDiff>")
    helper <- source[seq.int(first - 1L, after - 1L)]
    stats <- normalizePath(file.path(root, "inst", "include", "StatsUtils.h"),
                           winslash = "/", mustWork = TRUE)

    declaration <- "    const std::size_t nPolysRemaining = percentRemaining *"
    if (!checkedBaseline && any(helper == declaration)) {
        stop("Source contains the original unchecked estimate conversion; ",
             "rerun with --checked-baseline.", call. = FALSE)
    }
    if (checkedBaseline) {
        # Only the original implicit estimate conversion is instrumented.
        # The constructor rejects values outside the C++ conversion range
        # before casting. No sanitizer or copied scheduling algorithm is used.
        stopifnot(sum(helper == declaration) == 1L)
        helper[helper == declaration] <- sub(
            "std::size_t", "CheckedPolyCount", declaration, fixed = TRUE
        )
        cat("Baseline mode: instrumenting only the remaining-count conversion.\n")
    } else {
        cat("Fixed-source mode: compiling the production helper verbatim.\n")
    }

    support <- '
class CheckedPolyCount {
    std::size_t value_;
public:
    CheckedPolyCount(double value) {
        // Truncation of a value in (-1, 0) to unsigned zero is valid C++.
        const double upper = std::ldexp(1.0,
            std::numeric_limits<std::size_t>::digits);
        if (!std::isfinite(value) || value <= -1.0 || value >= upper) {
            throw std::runtime_error("guarded baseline: invalid size_t conversion prevented");
        }
        value_ = static_cast<std::size_t>(value);
    }
    operator std::size_t() const { return value_; }
};

std::size_t parse_count(const std::string& text) {
    const auto limit = std::numeric_limits<std::size_t>::max();
    if (text == "max") return limit;
    if (text == "max-1") return limit - 1;
    const auto value = std::stoull(text);
    if (value > limit) throw std::runtime_error("test count exceeds size_t");
    return static_cast<std::size_t>(value);
}
'
    wrapper <- '
[[cpp11::register]]
cpp11::writable::list run_polynomial_schedule(
    std::string current, std::string target, std::string workers,
    std::string processed, std::string elapsed, bool floating, std::string period
) {
    const auto currLim = parse_count(current);
    const auto threshold = parse_count(target);
    const auto maximum = parse_count(workers);
    const auto nPolys = parse_count(processed);
    // Sentinels ensure every fallback clears both outputs.
    std::size_t nThreads = 17;
    std::size_t polysPerThread = 23;
    std::string failure;
    std::fenv_t oldEnvironment;
    std::fegetenv(&oldEnvironment);
    std::feclearexcept(FE_ALL_EXCEPT);
    try {
        if (floating) {
            const double seconds = elapsed == "denorm_min" ?
                std::numeric_limits<double>::denorm_min() : std::stod(elapsed);
            SetThreadsPolys(currLim, threshold, nThreads, maximum,
                polysPerThread, nPolys, std::chrono::duration<double>(seconds));
        } else {
            using Nanoseconds = std::chrono::nanoseconds;
            const auto ticks = elapsed == "max" ?
                std::numeric_limits<Nanoseconds::rep>::max() : std::stoll(elapsed);
            if (period == "three-halves") {
                using CoarseTicks = std::chrono::duration<
                    Nanoseconds::rep, std::ratio<3, 2>>;
                SetThreadsPolys(currLim, threshold, nThreads, maximum,
                    polysPerThread, nPolys, CoarseTicks(ticks));
            } else if (period == "attoseconds") {
                using FineTicks = std::chrono::duration<Nanoseconds::rep, std::atto>;
                SetThreadsPolys(currLim, threshold, nThreads, maximum,
                    polysPerThread, nPolys, FineTicks(ticks));
            } else if (period == "nanoseconds") {
                SetThreadsPolys(currLim, threshold, nThreads, maximum,
                    polysPerThread, nPolys, Nanoseconds(ticks));
            } else {
                throw std::runtime_error("unknown test clock period");
            }
        }
    } catch (const std::exception& e) {
        failure = e.what();
    }
    const int invalid = std::fetestexcept(FE_INVALID | FE_DIVBYZERO);
    std::fesetenv(&oldEnvironment);
    const bool bounded = nThreads <= maximum &&
        ((nThreads == 0 && polysPerThread == 0) ||
         (nThreads >= 2 && polysPerThread > 0 &&
          polysPerThread <= std::numeric_limits<std::size_t>::max() / nThreads));
    using namespace cpp11::literals;
    return {"threads"_nm = std::to_string(nThreads),
            "polys"_nm = std::to_string(polysPerThread), "bounded"_nm = bounded,
            "invalid"_nm = invalid, "error"_nm = failure};
}
'
    code <- paste(c(
        '#include <cpp11.hpp>', '#include <algorithm>', '#include <chrono>',
        '#include <cmath>', '#include <cfenv>', '#include <limits>',
        '#include <stdexcept>', '#include <string>', '#include <type_traits>',
        '#include <ratio>',
        sprintf('#include %s', encodeString(stats, quote = '"')),
        minimum, support, helper, wrapper
    ), collapse = "\n")
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX14")

    case <- function(label, current = 500L, target = 2000L, workers = 8L,
                     processed = 1000L, elapsed = "1000000000",
                     floating = FALSE, threads = "0", polys = "0",
                     baseline = TRUE, period = "nanoseconds") {
        list(label = label, current = current, target = target,
             workers = workers, processed = processed, elapsed = elapsed,
             floating = floating, threads = threads, polys = polys,
             baseline = baseline, period = period)
    }
    cases <- list(
        case("uncapped batch", threads = "8", polys = "127"),
        case("15-second cap", elapsed = "20000000000", threads = "8", polys = "93"),
        case("30-second cap", elapsed = "60000000000", threads = "8", polys = "62"),
        case("fewer useful workers", current = 1500L, threads = "3", polys = "50"),
        case("requested worker limit", workers = 2L, threads = "2", polys = "509"),
        case("no relations yet", current = 0L, processed = 40L,
             threads = "8", polys = "150"),
        case("just below target with useful history", current = 1999L,
             processed = 1000000L, threads = "8", polys = "45"),
        case("just below target without a useful batch", current = 1999L),
        case("small remaining batch", current = 1900L),
        case("only one useful worker", current = 1750L),
        case("target reached", current = 2000L),
        case("target exceeded by one", current = 2001L),
        case("reported overshoot", current = 2010L),
        case("logarithm boundary overshoot", current = 2400L),
        case("large overshoot", current = 100000L),
        case("zero target", current = 0L, target = 0L),
        case("maximum counts reached", current = "max", target = "max"),
        case("rounded completion", current = "max-1", target = "max"),
        case("no processed polynomials", processed = 0L),
        case("zero worker limit", workers = 0L),
        case("one worker limit", workers = 1L),
        case("zero elapsed time", elapsed = "0"),
        case("negative elapsed time", elapsed = "-1", floating = TRUE),
        case("infinite elapsed time", elapsed = "Inf", floating = TRUE),
        case("NaN elapsed time", elapsed = "NaN", floating = TRUE),
        case("underflowing per-polynomial time", elapsed = "denorm_min",
             floating = TRUE, baseline = FALSE),
        case("maximum integral duration", elapsed = "max", baseline = FALSE),
        case("worker-scaled duration overflows its chrono representation",
             elapsed = "2305843009213693952", baseline = FALSE),
        case("full-batch duration overflows its chrono representation",
             current = 0L, processed = 40L, elapsed = "10000000000000",
             baseline = FALSE),
        case("worker-scaled duration fits the promoted unsigned representation",
             processed = 1000000000L, elapsed = "2000000000000000000",
             threads = "8", polys = "1"),
        case("coarse clock preserves duration comparison and division",
             elapsed = "1000", period = "three-halves", threads = "8", polys = "2"),
        case("clock conversion overflows the common comparison period",
             workers = 2L, elapsed = "8000000000000000000",
             period = "three-halves", baseline = FALSE),
        case("time budget conversion overflows the common comparison period",
             period = "attoseconds", baseline = FALSE),
        case("one polynomial exceeds time budget", elapsed = "5000000000000"),
        case("one polynomial fits time budget", elapsed = "3750000000000",
             threads = "8", polys = "1"),
        case("one polynomial still fits before the next integer tick",
             elapsed = "3750000000001", threads = "8", polys = "1"),
        case("one polynomial exceeds the budget at the next integer tick",
             elapsed = "3750000000125"),
        case("integer division retains one polynomial per worker",
             current = 1L, processed = 57L, workers = 25L,
             elapsed = "68400000000", threads = "25", polys = "1"),
        case("estimate outside size_t range", processed = "max"),
        case("large safe estimate", current = 1999L, processed = "max",
             threads = "8", polys = NA_character_, baseline = FALSE),
        case("sub-tick average time", elapsed = "1", threads = "8", polys = "127"),
        case("exact 15-second boundary", current = 1500L, elapsed = "100000000000",
             threads = "3", polys = "50"),
        case("15-second boundary before the next integer tick", current = 1500L,
             elapsed = "100000000100", threads = "3", polys = "50"),
        case("below 15-second boundary", current = 1500L, elapsed = "99000000000",
             threads = "3", polys = "50"),
        case("above 15-second boundary", current = 1500L, elapsed = "101000000000",
             threads = "3", polys = "49"),
        case("exact 30-second boundary", current = 1500L, elapsed = "200000000000",
             threads = "3", polys = "25"),
        case("30-second boundary before the next integer tick", current = 1500L,
             elapsed = "200000000100", threads = "3", polys = "25"),
        case("30-second boundary at the next integer tick", current = 1500L,
             elapsed = "200000000334", threads = "3", polys = "49"),
        case("below 30-second boundary", current = 1500L, elapsed = "199000000000",
             threads = "3", polys = "25"),
        case("above 30-second boundary", current = 1500L, elapsed = "201000000000",
             threads = "3", polys = "49")
    )
    if (checkedBaseline) {
        # Fixed-only cases include arithmetic hazards beyond the guarded
        # estimate conversion; do not run those against the original helper.
        cases <- Filter(function(x) x$baseline, cases)
    }
    failures <- character(0)
    for (input in cases) {
        tryCatch({
            asCount <- function(x) format(x, scientific = FALSE, trim = TRUE)
            result <- native$run_polynomial_schedule(
                asCount(input$current), asCount(input$target), asCount(input$workers),
                asCount(input$processed), input$elapsed, input$floating, input$period
            )
            if (nzchar(result$error)) stop(result$error, call. = FALSE)
            stopifnot(result$invalid == 0L, isTRUE(result$bounded),
                      identical(result$threads, input$threads))
            if (!is.na(input$polys)) {
                stopifnot(identical(result$polys, input$polys))
            }
        }, error = function(e) {
            failures <<- c(failures, paste(input$label, conditionMessage(e), sep = ": "))
        })
    }
    if (length(failures)) {
        writeLines(failures, stderr())
        stop(sprintf("%d of %d native scheduling cases failed.",
                     length(failures), length(cases)), call. = FALSE)
    }
    cat(sprintf("All %d native polynomial scheduling cases passed.\n", length(cases)))
}

args <- commandArgs(trailingOnly = TRUE)
checkedBaseline <- "--checked-baseline" %in% args
args <- args[args != "--checked-baseline"]
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".", checkedBaseline)
