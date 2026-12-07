# Manual development checks; not invoked by R CMD check or CI.
# Rscript --vanilla .github/development/test-matrix-workspaces.R [source-root] [results.rds]

main <- function(root, output = NULL) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    reduce <- readLines(file.path(root, "src", "ReduceMatrix.cpp"))
    start <- grep("^void ReduceMatrix\\(", reduce)
    source <- readLines(file.path(root, "src", "SolutionSearch.cpp"))
    first <- grep("^void ProcessFreeMat\\(", source)
    after <- grep("^void GetSolution\\(", source)
    stopifnot(length(start) == 1L, length(first) == 1L,
              length(after) == 1L, first < after)
    header <- encodeString(file.path(root, "inst", "include", "ReduceMatrix.h"),
                           quote = '"')
    maskAlias <- grep("^using BasisMask = ", source, value = TRUE)
    stopifnot(length(maskAlias) <= 1L)
    fixedMask <- length(maskAlias) == 1L
    if (!fixedMask) maskAlias <- "using BasisMask = unsigned long int;"
    packed <- any(grepl("std::vector<(BasisMask|unsigned long int)> &freeMat", source))
    wrapper <- '
[[cpp11::register]]
int matrix_word_bits() { return wordSize; }

[[cpp11::register]]
int matrix_mask_bits() { return std::numeric_limits<BasisMask>::digits; }

[[cpp11::register]]
cpp11::writable::list run_matrix_workspaces(cpp11::integers input, int rows, int cols) {
    if (rows <= 0 || cols <= 0 || input.size() != R_xlen_t(rows) * cols)
        throw std::runtime_error("Invalid matrix dimensions");
    const std::size_t stride = (cols + wordSize - 1) / wordSize;
    std::vector<std::bitset<wordSize>> reduced(rows * stride);
    for (int i = 0; i < rows; ++i) for (int j = 0; j < cols; ++j) {
        const int value = input[R_xlen_t(i) * cols + j];
        if (value != 0 && value != 1) throw std::runtime_error("Matrix is not binary");
        if (value) reduced[i * stride + j / wordSize].set(j % wordSize);
    }
    std::vector<std::size_t> permutation(cols);
    std::iota(permutation.begin(), permutation.end(), 0);
    ReduceMatrix(reduced, permutation, cols, rows);
    const std::size_t rank = reduced.size() / stride;
    if (rank == 0 || rank > std::size_t(std::min(rows, cols)))
        throw std::runtime_error("Fixture must have positive rank");
    std::vector<std::size_t> free(permutation.begin() + rank, permutation.end());
    std::sort(free.begin(), free.end());
    std::vector<std::uint8_t> basis(free.size() * cols);
    for (std::size_t i = 0; i < free.size(); ++i) basis[i * cols + free[i]] = 1;
    if (!free.empty()) ProcessFreeMat(reduced, permutation, basis, rank, cols);

    cpp11::writable::integers outReduced(rank * cols), outPermutation(cols);
    cpp11::writable::integers outFree(free.size()), outBasis(basis.size());
    for (std::size_t i = 0; i < rank; ++i) for (int j = 0; j < cols; ++j)
        outReduced[i * cols + j] = reduced[i * stride + j / wordSize].test(j % wordSize);
    for (int i = 0; i < cols; ++i) outPermutation[i] = permutation[i];
    for (std::size_t i = 0; i < free.size(); ++i) outFree[i] = free[i];
    for (std::size_t i = 0; i < basis.size(); ++i) outBasis[i] = basis[i];
    using namespace cpp11::literals;
    return {"rank"_nm = int(rank), "permutation"_nm = outPermutation,
            "reduced"_nm = outReduced, "free"_nm = outFree, "basis"_nm = outBasis};
}
'
    if (packed) {
        # Reconstruct all basis rows in mask-width batches for the existing
        # full-nullspace oracle and byte-baseline snapshots.
        wrapper <- sub(
            "for (std::size_t i = 0; i < free.size(); ++i) basis[i * cols + free[i]] = 1;",
            'const std::size_t width = std::numeric_limits<BasisMask>::digits;
    for (std::size_t offset = 0; offset < free.size(); offset += width) {
        std::vector<BasisMask> packedBasis(cols);
        const std::size_t count = std::min(width, free.size() - offset);
        for (std::size_t i = 0; i < count; ++i) packedBasis[free[offset + i]] = BasisMask{1} << i;
        ProcessFreeMat(reduced, permutation, packedBasis, rank, cols);
        for (std::size_t i = 0; i < count; ++i) for (int j = 0; j < cols; ++j)
            basis[(offset + i) * cols + j] = (packedBasis[j] >> i) & BasisMask{1};
    }', wrapper, fixed = TRUE)
        wrapper <- sub("if (!free.empty()) ProcessFreeMat(reduced, permutation, basis, rank, cols);",
                       "", wrapper, fixed = TRUE)
    }
    code <- paste(c('#include <cpp11.hpp>', '#include <algorithm>', '#include <cstdint>', '#include <limits>',
                    '#include <stdexcept>', paste("#include", header),
                    maskAlias,
                    reduce[seq.int(start, length(reduce))],
                    source[seq.int(first, after - 1L)], wrapper), collapse = "\n")
    oldLibs <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(oldLibs)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = oldLibs), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX17")
    if (fixedMask) stopifnot(native$matrix_mask_bits() == 64L)

    # Independent byte-matrix elimination computes rank, not the production
    # word-packed traversal, pivot permutation, or back-substitution algorithm.
    gf2_rank <- function(a) {
        rank <- 0L
        for (column in seq_len(ncol(a))) {
            if (rank == nrow(a)) break
            remaining <- seq.int(rank + 1L, nrow(a))
            candidates <- remaining[a[remaining, column] != 0L]
            if (!length(candidates)) next
            rank <- rank + 1L
            pivot <- candidates[[1L]]
            a[c(rank, pivot), ] <- a[c(pivot, rank), , drop = FALSE]
            for (row in remaining[remaining != rank]) {
                if (a[row, column]) a[row, ] <- (a[row, ] + a[rank, ]) %% 2L
            }
        }
        rank
    }
    small <- rbind(c(1L, 1L, 0L), c(0L, 1L, 1L))
    changing <- cbind(diag(5L), matrix(0L, 5L, 5L))
    changing[5L, 6:10] <- 1L
    changing[3L, 5L] <- 1L
    changing[2L, 7:8] <- 1L
    fixtures <- list(triangle = small, full_rank = diag(3L),
                     changing_dependencies = changing,
                     rank_deficient = rbind(small, small[1L, ], small[1L, ]),
                     noncontiguous_free = cbind(0L, small, 0L),
                     dense_single_row = matrix(1L, 1L, 11L))
    set.seed(7281)
    width <- native$matrix_word_bits()
    for (cols in unique(c(width - 1L, width, width + 1L,
                          2L * width - 1L, 2L * width, 2L * width + 1L))) {
        a <- matrix(as.integer(runif(12L * cols) < 0.4), nrow = 12L)
        # Empty columns between populated columns exercise rows.clear().
        a[, c(1L, 4L)] <- 0L
        # Include a dependent row while retaining positive rank.
        a[12L, ] <- a[2L, ]
        fixtures[[paste0("word_boundary_", cols)]] <- a
    }
    results <- lapply(fixtures, function(a) {
        answer <- native$run_matrix_workspaces(as.integer(t(a)), nrow(a), ncol(a))
        rank <- gf2_rank(a)
        reduced <- matrix(answer$reduced, nrow = answer$rank, byrow = TRUE)
        basis <- matrix(answer$basis, nrow = ncol(a) - rank, ncol = ncol(a), byrow = TRUE)
        originalOrder <- reduced[, order(answer$permutation), drop = FALSE]
        stopifnot(identical(answer$rank, rank),
                  identical(sort(answer$permutation), seq_len(ncol(a)) - 1L),
                  gf2_rank(rbind(a, originalOrder)) == rank)
        pivots <- reduced[, seq_len(rank), drop = FALSE]
        stopifnot(all(diag(pivots) == 1L), all(pivots[lower.tri(pivots)] == 0L))
        if (nrow(basis)) {
            stopifnot(all((a %*% t(basis)) %% 2L == 0L),
                      all(basis[, answer$free + 1L, drop = FALSE] == diag(nrow(basis))))
        }
        answer
    })
    stopifnot(identical(results$triangle$permutation, 0:2),
              identical(results$triangle$reduced, as.integer(t(small))),
              identical(results$triangle$basis, c(1L, 1L, 1L)))
    if (!is.null(output)) saveRDS(results, output)
    cat(sprintf("Passed %d native matrix workspace cases (rank, row space, pivots, and nullspace).\n",
                length(results)))
}
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 2L)
main(if (length(args)) args[[1L]] else ".",
     if (length(args) == 2L) args[[2L]] else NULL)
