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
        single, merge, collect, wrapper), collapse = "\n")
    previous <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(previous)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = previous), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX17")
    stopifnot(native$run_pending_synthetic() == 8L)
    totals <- c(smooth = 0L, paired = 0L, pending = 0L, stored_prefix = 0L,
                negative = 0L, repeated = 0L)
    for (value in c("1022117", "10097063",
        "7293469445285646172092483905177589838606665884410340391954917800303813280275279")) {
        for (segment in c(32L, 64L)) for (workers in 1:4) {
            answer <- native$run_pending_collection(value, segment, workers)
            totals <- totals + unlist(answer)
        }
    }
    stopifnot(all(totals > 0L))
    stopifnot(native$transferred_node_checks() > 0L)
    cat("Passed 8 synthetic merge stages and 24 MPQS collections (648 polynomials).\n")
    cat("Checks:", paste(names(totals), totals, collapse = ", "), "\n")
    cat("Transferred node identities checked:",
                          native$transferred_node_checks(), "\n")
}
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
