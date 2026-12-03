# Run in a fresh R process, not by sourcing this file into an interactive session:
# Rscript --vanilla .github/development/test-divisor-allocations.R [library-root]
# A supplied library root must contain the exact package build to measure.
# This diagnostic is manual development tooling, not part of R CMD check or CI.

main <- function(libraryRoot, sourceFile) {
    stopifnot(!interactive())
    if (!is.null(libraryRoot)) {
        libraryRoot <- normalizePath(libraryRoot, winslash = "/", mustWork = TRUE)
        stopifnot(dir.exists(file.path(libraryRoot, "RcppBigIntAlgos")))
        .libPaths(c(libraryRoot, .libPaths()))
    }
    loadNamespace("RcppBigIntAlgos")
    installed <- normalizePath(find.package("RcppBigIntAlgos"), winslash = "/")
    if (!is.null(libraryRoot)) {
        stopifnot(identical(dirname(installed), libraryRoot))
    }
    cat("Measured package:", installed, "\n")
    cat("Package version:", as.character(utils::packageVersion("RcppBigIntAlgos")),
        "\n")

    oldLibs <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(oldLibs)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = oldLibs), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    counter <- new.env(parent = globalenv())
    cpp11::cpp_source(file = sourceFile, env = counter, cxx_std = "CXX14")

    # Build fixtures before measuring, so gmp's R conversion work is excluded.
    # 2^8 * 3^6 * 5^4 has 315 positive divisors and exercises every temporary.
    multiword <- as.character(gmp::as.bigz(2L)^40L * gmp::as.bigz(3L)^12L)
    inputs <- list(
        positive = 1000L,
        negative = -1000L,
        many_divisors = 116640000L,
        many_negative_divisors = -116640000L,
        exact_multiword = multiword,
        exact_negative_multiword = paste0("-", multiword),
        positive_unit = 1L,
        negative_unit = -1L,
        mixed_vector = c(-1000L, -1L, 1L, 1000L)
    )
    run <- function(input) {
        RcppBigIntAlgos::divisorsBig(input, nThreads = 1L)
    }
    # Exercise each path once before installing the counter. The hook wrappers
    # delegate to the original callbacks and do not take ownership of memory.
    invisible(lapply(inputs, run))
    counter$install_gmp_counter()
    on.exit(counter$restore_gmp_allocator(), add = TRUE)

    failures <- character(0)
    for (name in names(inputs)) {
        for (repetitions in c(1L, 100L)) {
            counter$start_gmp_measurement()
            result <- NULL
            for (i in seq_len(repetitions)) {
                result <- run(inputs[[name]])
            }
            stats <- counter$stop_gmp_measurement()
            # Results are still alive: the returned bigz raw payload should
            # not require any of FactorNum's temporary GMP limb allocations.
            stopifnot(!is.null(result), stats$size_mismatches == 0)
            if (stats$allocations == 0) {
                stop("No GMP allocations observed; verify the counter and package",
                     " use the same GMP library", call. = FALSE)
            }
            cat(sprintf("%-25s calls=%3d allocations=%6.0f outstanding=%5.0f blocks / %8.0f bytes\n",
                        name, repetitions, stats$allocations, stats$blocks, stats$bytes))
            if (stats$blocks != 0 || stats$bytes != 0) {
                failures <- c(failures, sprintf("%s (%d calls)", name, repetitions))
            }
        }
    }

    if (length(failures)) {
        stop("Unreleased GMP allocations in: ", paste(failures, collapse = ", "),
             call. = FALSE)
    }
    cat("All 18 allocation measurements returned to zero outstanding GMP blocks and bytes.\n")
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
fileArg <- grep("^--file=", commandArgs(), value = TRUE)
stopifnot(length(fileArg) == 1L)
sourceFile <- sub("[.]R$", ".cpp", normalizePath(sub("^--file=", "", fileArg),
                                              winslash = "/", mustWork = TRUE))
main(if (length(args)) args[[1L]] else NULL, sourceFile)
