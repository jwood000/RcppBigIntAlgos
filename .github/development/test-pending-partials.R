# Development-only actual SinglePoly/MergeMaster regression; no installed hooks.
# Rscript --vanilla .github/development/test-pending-partials.R [source-root]
main <- function(root) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    extract <- function(file, first, after) {
        lines <- readLines(file.path(root, "src", file))
        begin <- grep(first, lines)
        end <- grep(after, lines)
        stopifnot(length(begin) == 1L, length(end) == 1L, end > begin)
        lines[seq.int(begin, end - 1L)]
    }
    include <- function(...) sprintf('#include %s', encodeString(
        normalizePath(file.path(root, ...), winslash = "/", mustWork = TRUE),
        quote = '"'))
    polynomial <- readLines(file.path(root, "inst", "include", "Polynomial.h"))
    # Expose fields only in this temporary translation unit. The method bodies
    # below are extracted unchanged, including the actual member signatures.
    polynomial <- sub("^private:$", "public:", polynomial)
    polynomial <- polynomial[!grepl('^#include "', polynomial)]
    single <- readLines(file.path(root, "src", "MultiPoly.cpp"))
    stopifnot(identical(single[[1L]], '#include "MultPoly.h"'))
    single <- single[-1L]
    scan <- extract("MultiPoly.cpp", "^            for \\(int first = 0;",
                    "^            for \\(const auto lrgLog:")
    scan <- c('[[cpp11::register]]',
        'cpp11::writable::integers scan_candidates(cpp11::integers input, int cutoff, int chunk) {',
        'const std::vector<logType> myLogs(input.begin(), input.end());',
        'const logType theCut = cutoff; const int vecMaxSize = input.size();',
        'std::vector<int> largeLogs;', scan,
        'return cpp11::writable::integers(largeLogs.begin(), largeLogs.end());', '}')
    merge <- extract("Polynomial.cpp", "^void Polynomial::MergeMaster\\(",
                     "^void GetNPrimes\\(")
    collect <- extract("Polynomial.cpp", "^void Polynomial::SievePolys\\(",
                       "^void Polynomial::InitialParSieve\\(")
    sieve <- extract("SieveUtils.cpp", "^int int_invert\\(",
                     "^std::vector<int> GetPrimesQuadRes\\(")
    script <- commandArgs(FALSE)
    script <- sub("^--file=", "", script[grepl("^--file=", script)])
    stopifnot(length(script) == 1L)
    wrapper <- readLines(file.path(dirname(script), "test-pending-partials.cpp"))
    code <- paste(c('#include <cpp11.hpp>', '#include <gmpxx.h>',
        '#include <algorithm>', '#include <iterator>', '#include <utility>',
        '#include <stdexcept>', '#include <map>',
        include("inst", "include", "MultPoly.h"),
        include("inst", "include", "StatsUtils.h"), polynomial,
        include("src", "TonelliShanks.cpp"), sieve,
        single, merge, collect, wrapper, scan), collapse = "\n")
    previous <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(previous)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = previous), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX17")
    # Compare the actual scan against an independent ordered R selection.
    # Include block edges, short tails, strict thresholds, and safe large offsets.
    scans <- 0L
    checkScan <- function(logs, cutoff) {
        for (chunk in c(0L, .Machine$integer.max - max(0L, length(logs) - 1L))) {
            stopifnot(identical(native$scan_candidates(logs, cutoff, chunk),
                as.integer(which(logs > cutoff) - 1L + chunk)))
            scans <<- scans + 1L
        }
    }
    set.seed(7281)
    for (size in c(0L, 1L, 127L, 128L, 129L, 255L, 256L, 257L)) {
        checkScan(rep(42L, size), 42L)
        checkScan(rep(43L, size), 42L)
        checkScan(rep(0L, size), 0L)
        checkScan(rep(65535L, size), 65535L)
        sparse <- rep(41L, size)
        hits <- c(1L, 127L, 128L, 129L, 255L, 256L, 257L, size)
        sparse[hits[hits > 0L & hits <= size]] <- 43L
        checkScan(sparse, 42L)
        checkScan(sample.int(65536L, size, replace = TRUE) - 1L, 32767L)
    }
    stopifnot(native$run_pending_synthetic() == 8L)
    totals <- c(smooth = 0L, paired = 0L, pending = 0L, stored_prefix = 0L,
                negative = 0L, repeated = 0L)
    for (value in c("1022117", "10097063",
        "7293469445285646172092483905177589838606665884410340391954917800303813280275279")) {
        for (segment in c(32L, 64L, 128L)) for (workers in 1:4) {
            answer <- native$run_pending_collection(value, segment, workers)
            totals <- totals + unlist(answer)
        }
    }
    stopifnot(all(totals > 0L))
    stopifnot(native$transferred_node_checks() > 0L)
    cat(sprintf("Passed %d candidate scans, 8 synthetic merge stages, and 36 MPQS collections (972 polynomials).\n", scans))
    cat("Checks:", paste(names(totals), totals, collapse = ", "), "\n")
    cat("Transferred node identities checked:",
                          native$transferred_node_checks(), "\n")
}
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
