# Manual native regression checks; excluded from package archives and CI.
# Rscript --vanilla .github/development/test-solution-search.R [source-root]
main <- function(root) {
    root <- normalizePath(root, mustWork = TRUE)
    source <- readLines(file.path(root, "src", "SolutionSearch.cpp"))
    include <- function(path) paste("#include", encodeString(
        file.path(root, path), quote = '"'))
    begin <- grep("        const BasisMask myLim =", source, fixed = TRUE)
    end <- grep("        bool bSuccess =", source, fixed = TRUE)
    stopifnot(length(begin) == 1L, length(end) == 1L, begin < end)
    schedule <- c('[[cpp11::register]]',
        'cpp11::writable::doubles schedule_case(int nullity, double workers) {',
        'const std::size_t lenFree = nullity, nThreads = workers;',
        source[seq.int(begin, end - 1L)],
        'return {double(attemptLimit), double(activeThreads), double(sampSize)};', '}')
    # Instrument only the actual reconstruction. Thread-local observations keep
    # the parallel whole-search checks independent of these single-call checks.
    source <- gsub("mpz_pow_ui(", "observed_pow_ui(", source, fixed = TRUE)
    source <- gsub("mpz_powm_ui(", "observed_powm_ui(", source, fixed = TRUE)
    script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
    wrapper <- readLines(file.path(dirname(script), "test-solution-search.cpp"))
    marker <- match("// Production definitions are inserted here.", wrapper)
    stopifnot(!is.na(marker))
    code <- paste(c('#include <cpp11.hpp>', include("inst/include/SolutionSearch.h"),
        wrapper[seq_len(marker - 1L)], include("src/ReduceMatrix.cpp"), source,
        wrapper[seq.int(marker + 1L, length(wrapper))], schedule), collapse = "\n")
    old <- Sys.getenv(c("PKG_LIBS", "PKG_CXXFLAGS"), unset = NA_character_)
    on.exit(for (key in names(old)) {
        if (is.na(old[[key]])) Sys.unsetenv(key) else
            do.call(Sys.setenv, setNames(list(old[[key]]), key))
    }, add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp -pthread"),
        PKG_CXXFLAGS = paste(Sys.getenv("PKG_CXXFLAGS"),
            paste0("-I", shQuote(file.path(root, "inst/include")))))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX17")

    # Independent byte elimination supplies rank; A*basis=0 and unit free
    # coordinates establish a complete basis across packed-word boundaries.
    rank2 <- function(a) {
        rank <- 0L
        for (column in seq_len(ncol(a))) {
            if (rank == nrow(a)) break
            rows <- seq.int(rank + 1L, nrow(a))
            candidates <- rows[a[rows, column] != 0L]
            if (!length(candidates)) next
            rank <- rank + 1L
            pivot <- candidates[1L]
            a[c(rank, pivot), ] <- a[c(pivot, rank), , drop = FALSE]
            for (row in setdiff(rows, rank)) if (a[row, column])
                a[row, ] <- (a[row, ] + a[rank, ]) %% 2L
        }
        rank
    }
    small <- rbind(c(1L, 1L, 0L), c(0L, 1L, 1L))
    matrices <- list(small, cbind(0L, small, 0L), rbind(small, small),
                     diag(5L), matrix(0L, 3L, 5L))
    set.seed(7281)
    for (nullity in c(1L, 59L, 60L, 61L, 63L, 64L, 65L, 127L, 128L, 129L, 130L)) {
        a <- cbind(diag(4L), matrix(sample(0:1, 4L * nullity, TRUE), 4L))
        a <- a[, sample.int(ncol(a)), drop = FALSE]
        matrices[[length(matrices) + 1L]] <- rbind(a, a[1L, ])
    }
    for (a in matrices) {
        out <- native$basis_case(as.integer(t(a)), nrow(a), ncol(a))
        rank <- rank2(a); nullity <- ncol(a) - rank
        basis <- matrix(out$basis, nullity, ncol(a), byrow = TRUE)
        stopifnot(out$rank == rank, length(out$free) == nullity,
            identical(sort(out$permutation), seq_len(ncol(a)) - 1L),
            all((a %*% t(basis)) %% 2L == 0L))
        if (nullity)
            stopifnot(all(basis[, out$free + 1L, drop = FALSE] == diag(nullity)))
    }
    stopifnot(native$high_mask_case()) # Highest mask bit and XOR cancellation.
    stopifnot(native$multiword_mask_cases()) # High words and cross-word cancellation.
    stopifnot(native$proper_factor_cases()) # Noncoprime relations and zero gcd residues.

    # All relations independently satisfy x^2 = product(base^exponent) mod 77.
    searches <- 0L
    check <- function(a, values, expected = c("7", "11"), workers = c(0L, 1L, 8L),
                      splits = 0:length(values)) {
        stopifnot(nrow(a) == length(values))
        for (i in seq_len(nrow(a))) {
            rhs <- gmp::as.bigz(1)
            if (ncol(a)) rhs <- (-rhs)^a[i, 1L]
            if (ncol(a) > 1L) rhs <- rhs * gmp::as.bigz(23)^a[i, 2L]
            stopifnot(gmp::as.bigz(values[i])^2L %% 77L == rhs %% 77L)
        }
        for (split in splits) for (threads in workers) for (view in c(FALSE, TRUE)) {
            stopifnot(identical(native$search_case(as.integer(t(a)), nrow(a), ncol(a),
                as.character(values), split, threads, view), expected))
            searches <<- searches + 1L
        }
    }
    pair <- rbind(c(0L, 1L), c(0L, 1L))
    check(pair, c(10, 32), workers = c(0L, 1L, 2L, 8L, 1001L))
    check(matrix(integer(), 0L, 0L), character(), c("101", "103"))
    check(matrix(c(0L, 1L), 1L), 10, c("101", "103")) # Full rank.
    check(matrix(c(0L, 2L), 1L), 12) # Rank zero, useful dependency.
    check(matrix(c(0L, 2L), 1L), 23, c("101", "103")) # Trivial gcd.
    check(matrix(integer(), 1L, 0L), 34)
    check(matrix(2L, 1L, 1L), 34) # Even sign exponent, no factor-base entries.
    check(rbind(pair, c(0L, 0L)), c(10, 32, 1), workers = c(1L, 2L, 3L))
    # Only the last free column yields a factor: it used to be discarded.
    # Rank-one fixtures also force a pivot-column permutation.
    for (rows in c(65L, 66L, 128L, 129L, 130L)) {
        a <- matrix(0L, rows, 2L); values <- rep(1L, rows)
        if (rows %in% c(66L, 130L)) {
            a[c(12L, 31L), 2L] <- 1L; values[c(12L, 31L)] <- 10L
        }
        values[rows] <- 34L
        check(a, values, workers = c(1L, 8L), splits = c(0L, rows %/% 2L, rows))
    }
    values <- c("10", "32", "123456789", "987654321")
    for (split in 0:length(values)) {
        stopifnot(native$view_case(values, split))
        for (view in c(FALSE, TRUE)) stopifnot(identical(native$search_case(
            as.integer(t(pair)), 2L, 2L, values, split, 8L, view), c("7", "11")))
    }
    stopifnot(native$view_case(character(), 0L))
    for (nullity in c(1L, 2L, 9L, 10L, 63L, 64L, 65L)) {
        limit <- if (nullity >= 10L) 1000 else 2^nullity - 1
        for (workers in c(0, 1, 2, 8, limit, limit + 1, 2147483647)) {
            active <- max(1, min(workers, limit))
            stopifnot(identical(native$schedule_case(nullity, workers),
                c(limit, active, active * floor(limit / active))))
        }
    }

    # Actual power branches at cutoff-1/cutoff/cutoff+1, including the <=2
    # exact-power exception. No synthetic timing or historical source variants.
    bases <- c("2", "3", "97", "1000003", "1000000007", "9007199254740881",
               as.character(gmp::nextprime(gmp::as.bigz(10)^25L)))
    pairs <- list(c("7", "11"), as.character(c(gmp::nextprime(gmp::as.bigz(10)^50L),
                                               gmp::nextprime(gmp::as.bigz(10)^51L))))
    bits <- function(x) nchar(as.character(gmp::as.bigz(x), b = 2L))
    powers <- 0L
    for (pq in pairs) {
        n <- prod(gmp::as.bigz(pq))
        for (b in c(bases, as.character(n^5L + 1L))) {
            cutoff <- max(2L, (4L * bits(n)) %/% bits(b))
            stopifnot(gmp::gcd(gmp::as.bigz(b), n) == 1)
            for (offset in -1L:1L) {
                stopifnot(native$power_case(b, as.integer(cutoff + offset),
                                           pq[1L], pq[2L], offset > 0L))
                powers <- powers + 1L
            }
        }
        for (exponent in c(255L, 1000L, 8192L, 32768L)) {
            stopifnot(native$power_case("97", exponent, pq[1L], pq[2L], TRUE))
            powers <- powers + 1L
        }
    }
    cat(sprintf("Passed %d matrix/dependency cases, %d searches, proper-factor/view/schedule checks, and %d power cases.\n",
                length(matrices), searches, powers))
}
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
