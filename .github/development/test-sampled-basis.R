# Manual development checks; not invoked by R CMD check or CI.
# Rscript --vanilla .github/development/test-sampled-basis.R [source-root] [results.rds]

main <- function(root, output = NULL) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    source <- readLines(file.path(root, "src", "SolutionSearch.cpp"))
    reduce <- readLines(file.path(root, "src", "ReduceMatrix.cpp"))
    anchor <- function(lines, text) {
        found <- grep(text, lines, fixed = TRUE)
        stopifnot(length(found) == 1L)
        found
    }
    helpersStart <- anchor(source, "void ProcessFreeMat(")
    legacyBits <- grep("std::vector<std::uint8_t> MyIntToBit(", source, fixed = TRUE)
    stopifnot(length(legacyBits) <= 1L, all(legacyBits < helpersStart))
    if (length(legacyBits)) helpersStart <- legacyBits
    helpersEnd <- anchor(source, "void SolutionSearch(")
    setupStart <- anchor(source, "for (std::size_t i = newNrow; i < nCols; ++i)")
    setupEnd <- anchor(source, "std::generate(sample.begin(), sample.end(), gen);")
    reduceStart <- anchor(reduce, "void ReduceMatrix(")
    stopifnot(helpersStart < helpersEnd, helpersEnd < setupStart, setupStart < setupEnd)
    helpers <- source[seq.int(helpersStart, helpersEnd - 1L)]
    legacySignature <- any(grepl("std::size_t lenFree,", helpers, fixed = TRUE))
    maskAlias <- grep("^using BasisMask = ", source, value = TRUE)
    stopifnot(length(maskAlias) <= 1L)
    fixedMask <- length(maskAlias) == 1L
    if (!fixedMask) maskAlias <- "using BasisMask = unsigned long int;"
    packed <- any(grepl("std::vector<(BasisMask|unsigned long int)> &freeMat", helpers))
    setup <- source[seq.int(setupStart, setupEnd)]
    header <- encodeString(file.path(root, "inst", "include", "ReduceMatrix.h"), quote = '"')
    before <- '
cpp11::writable::list run(cpp11::integers input, int rows, int cols, int threads) {
    if (rows <= 0 || cols <= 0 || input.size() != R_xlen_t(rows) * cols || threads <= 0)
        cpp11::stop("Invalid fixture dimensions");
    const std::size_t nCols = cols, nThreads = threads;
    const std::size_t stride = (nCols + wordSize - 1) / wordSize;
    std::vector<std::bitset<wordSize>> nullMat(rows * stride);
    for (int i = 0; i < rows; ++i) for (int j = 0; j < cols; ++j) {
        const int value = input[R_xlen_t(i) * cols + j];
        if (value != 0 && value != 1) cpp11::stop("Matrix is not binary");
        if (value) nullMat[i * stride + j / wordSize].set(j % wordSize);
    }
    std::vector<std::size_t> myCols(nCols);
    std::iota(myCols.begin(), myCols.end(), 0);
    ReduceMatrix(nullMat, myCols, nCols, rows);
    const std::size_t newNrow = nullMat.size() / stride;
    if (newNrow == 0 || newNrow >= nCols) cpp11::stop("Fixture needs positive rank and nullity");
    const mpz_class myNum(221);
    std::vector<std::size_t> freeVariables;
'
    after <- '
    const std::size_t width = std::numeric_limits<Mask>::digits;
    const std::size_t represented = std::min(lenFree, width);
    const Mask expectedLimit = represented == width ? std::numeric_limits<Mask>::max() :
        (Mask{1} << represented) - Mask{1};
    std::mt19937 referenceEngine(42);
    std::uniform_int_distribution<Mask> referenceDistribution(1, expectedLimit);
    for (auto mask : sample) if (mask != referenceDistribution(referenceEngine))
        cpp11::stop("Production sample order changed");
    const Mask top = Mask{1} << (represented - 1);
    const std::vector<Mask> masks = {0, 1, top, Mask(top | 1), expectedLimit};
    std::vector<std::uint8_t> exponents(nCols, 0);
    std::vector<mpz_class> base, values(nCols);
    for (std::size_t i = 0; i < nCols; ++i) values[i] = (i % 3 == 0) ? 103 : 1;
    cpp11::writable::strings outcomes(masks.size()), outMasks(masks.size()), outSamples(sample.size());
    for (std::size_t i = 0; i < masks.size(); ++i) {
        std::vector<mpz_class> factors = {101, 103, 107, 109, 113, 127};
        std::vector<char> res(3, 1);
        GetSolution(freeMat, exponents, freeVariables, base, values, factors, myNum,
                    nCols, 1, masks[i], 1, res);
        if (res[0] != 1 || res[2] != 1 || factors[0] != 101 || factors[1] != 103 ||
            factors[4] != 113 || factors[5] != 127) cpp11::stop("Other thread slots changed");
        outcomes[i] = std::to_string(int(res[1])) + ":" + factors[2].get_str() + ":" + factors[3].get_str();
        outMasks[i] = std::to_string(masks[i]);
    }
    for (std::size_t i = 0; i < sample.size(); ++i) outSamples[i] = std::to_string(sample[i]);
    cpp11::writable::integers outBasis(freeMat.size()), outFree(freeVariables.size()), outCols(nCols);
    for (std::size_t i = 0; i < freeMat.size(); ++i) outBasis[i] = freeMat[i];
    for (std::size_t i = 0; i < freeVariables.size(); ++i) outFree[i] = freeVariables[i] + myMin;
    for (std::size_t i = 0; i < nCols; ++i) outCols[i] = myCols[i];
    using namespace cpp11::literals;
    return {"rank"_nm = int(newNrow), "nullity"_nm = int(lenFree), "width"_nm = int(width),
            "permutation"_nm = outCols, "free"_nm = outFree, "basis"_nm = outBasis,
            "limit"_nm = std::to_string(myLim), "samples"_nm = outSamples,
            "masks"_nm = outMasks, "outcomes"_nm = outcomes};
}
'
    if (packed) {
        after <- sub("freeMat, exponents, freeVariables, base", "freeMat, exponents, base",
                     after, fixed = TRUE)
        after <- sub("outBasis(freeMat.size())", "outBasis(freeVariables.size() * nCols)",
                     after, fixed = TRUE)
        after <- sub("for (std::size_t i = 0; i < freeMat.size(); ++i) outBasis[i] = freeMat[i];",
                     'for (std::size_t i = 0; i < freeVariables.size(); ++i)
        for (std::size_t j = 0; j < nCols; ++j)
            outBasis[i * nCols + j] = (freeMat[j] >> i) & Mask{1};', after, fixed = TRUE)
        after <- sub("freeVariables[i] + myMin", "freeVariables[i]", after, fixed = TRUE)
    }
    if (legacySignature) after <- sub("masks[i], 1, res);",
        "masks[i], lenFree, 1, res);", after, fixed = TRUE)
    # Keep the production alias and helper/setup bodies unchanged in the native
    # copy. The supplemental copy narrows masks to 32 bits for comparison with
    # historical behavior; production fixed-width masks remain 64 bits on every
    # supported platform. This is not another platform's ABI/library test.
    nativeCode <- c("namespace native_mask {", maskAlias, "using Mask = BasisMask;",
                    helpers, before, setup, after, "}")
    simulatedCode <- gsub("unsigned long int", "std::uint32_t", nativeCode, fixed = TRUE)
    simulatedCode <- gsub("std::uint64_t", "std::uint32_t", simulatedCode, fixed = TRUE)
    simulatedCode <- gsub("\\b1UL\\b", "Mask{1}", simulatedCode)
    simulatedCode[1L] <- "namespace mask32 {"
    wrapper <- '
[[cpp11::register]]
cpp11::writable::list run_sampled_basis(cpp11::integers input, int rows, int cols,
                                      int threads, bool simulated) {
    return simulated ? mask32::run(input, rows, cols, threads) : native_mask::run(input, rows, cols, threads);
}
[[cpp11::register]]
int sampled_mask_bits() { return std::numeric_limits<native_mask::Mask>::digits; }
'
    code <- paste(c('#include <cpp11.hpp>', '#include <algorithm>', '#include <cstdint>', '#include <limits>',
                    '#include <random>', '#include <string>', paste("#include", header),
                    reduce[seq.int(reduceStart, length(reduce))], nativeCode, simulatedCode, wrapper),
                  collapse = "\n")
    oldLibs <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(oldLibs)) Sys.unsetenv("PKG_LIBS") else Sys.setenv(PKG_LIBS = oldLibs), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX17")
    if (fixedMask) stopifnot(native$sampled_mask_bits() == 64L)

    # Independent byte-matrix Gauss-Jordan elimination solves the full basis
    # for the production pivot columns, without using its back-substitution.
    full_basis <- function(a, permutation, rank) {
        stopifnot(identical(sort(permutation), seq_len(ncol(a)) - 1L))
        b <- a[, permutation + 1L, drop = FALSE]
        for (j in seq_len(rank)) {
            candidates <- seq.int(j, nrow(b))
            pivot <- candidates[b[candidates, j] != 0L][1L]
            stopifnot(!is.na(pivot))
            b[c(j, pivot), ] <- b[c(pivot, j), , drop = FALSE]
            for (i in setdiff(seq_len(nrow(b)), j)) {
                if (b[i, j]) b[i, ] <- (b[i, ] + b[j, ]) %% 2L
            }
        }
        if (nrow(b) > rank) stopifnot(all(b[seq.int(rank + 1L, nrow(b)), ] == 0L))
        free <- sort(permutation[seq.int(rank + 1L, ncol(a))])
        basis <- matrix(0L, length(free), ncol(a))
        for (i in seq_along(free)) {
            basis[i, free[i] + 1L] <- 1L
            basis[i, permutation[seq_len(rank)] + 1L] <- b[seq_len(rank), match(free[i], permutation)]
        }
        stopifnot(all((a %*% t(basis)) %% 2L == 0L),
                  all(basis[, free + 1L, drop = FALSE] == diag(length(free))))
        list(free = free, basis = basis)
    }
    results <- list()
    storedBytes <- cappedBytes <- fullBytes <- cases <- 0L
    for (simulated in c(FALSE, TRUE)) {
        width <- if (simulated) 32L else native$sampled_mask_bits()
        for (nullity in c(1L, 4L, 8L, width - 1L, width, width + 1L, 2L * width + 7L)) {
            for (gaps in c(FALSE, TRUE)) {
                rank <- 5L
                pivots <- diag(rank)
                pivots[cbind(1:4, 2:5)] <- 1L
                tail <- outer(seq_len(rank), seq_len(nullity), function(i, j) (i * j + i + j) %% 3L == 0L)
                tail[1L, ] <- TRUE
                a <- cbind(pivots, tail)
                if (gaps) {
                    # Zero columns before and between later pivots force a sorted,
                    # noncontiguous free-column map, including a nonzero offset.
                    a[, rank + 1L] <- 0L
                    order <- c(1L, rank + 1L, 2L, if (nullity > 1L) rank + 2L,
                               setdiff(seq_len(ncol(a)), c(1L, 2L, rank + 1L,
                                                        if (nullity > 1L) rank + 2L)))
                    a <- a[, order, drop = FALSE]
                }
                a <- rbind(a, a[2L, ], (a[1L, ] + a[3L, ]) %% 2L)
                previous <- NULL
                for (threads in c(1L, 2L, 8L)) {
                    answer <- native$run_sampled_basis(as.integer(t(a)), nrow(a), ncol(a), threads, simulated)
                    oracle <- full_basis(a, answer$permutation, answer$rank)
                    keep <- min(nullity, width)
                    count <- length(answer$free)
                    basis <- matrix(answer$basis, nrow = count, byrow = TRUE)
                    stopifnot(answer$rank == rank, answer$nullity == nullity, answer$width == width,
                              count %in% c(nullity, keep),
                              identical(answer$free, oracle$free[seq_len(count)]),
                              all(basis == oracle$basis[seq_len(count), , drop = FALSE]),
                              all((a %*% t(basis)) %% 2L == 0L))
                    if (gaps && nullity > 1L) stopifnot(any(diff(oracle$free) > 1L))
                    if (nullity > width) stopifnot(any(a[, oracle$free[seq.int(keep + 1L, nullity)] + 1L] != 0L))
                    limit <- min(gmp::as.bigz(2)^nullity - 1L, gmp::as.bigz(2)^width - 1L)
                    sampleSize <- threads * (as.integer(min(limit, 1000L)) %/% threads)
                    stopifnot(answer$limit == as.character(limit), length(answer$samples) == sampleSize)
                    if (!is.null(previous)) stopifnot(identical(answer$samples, head(previous, sampleSize)))
                    previous <- answer$samples
                    selections <- lapply(seq_along(answer$masks), function(i) {
                        mask <- gmp::as.bigz(answer$masks[i])
                        bits <- integer(nullity)
                        for (j in seq_len(nullity)) {
                            bits[j] <- as.integer(mask %% 2L)
                            mask <- mask %/% 2L
                        }
                        stopifnot(mask == 0, all(bits[seq_len(nullity) > keep] == 0L))
                        chosen <- as.vector(crossprod(bits, oracle$basis)) %% 2L != 0L
                        x <- prod(gmp::as.bigz(ifelse(seq_len(ncol(a)) %% 3L == 1L, 103L, 1L))[chosen]) %% 221L
                        pair <- c(gmp::gcd.bigz(x - 1L, 221L), gmp::gcd.bigz(x + 1L, 221L))
                        expected <- if (any(chosen) && all(pair > 1L))
                            paste(c(1L, sort(as.integer(pair))), collapse = ":") else "0:107:109"
                        stopifnot(answer$outcomes[i] == expected)
                        as.integer(chosen)
                    })
                    # Snapshots exclude only deliberately omitted basis rows;
                    # original nullity, sampled masks/order and results remain.
                    answer$free <- head(answer$free, keep)
                    answer$basis <- as.integer(t(basis[seq_len(keep), , drop = FALSE]))
                    answer$selections <- selections
                    name <- paste(if (simulated) "mask32" else "native", nullity, gaps, threads, sep = "_")
                    results[[name]] <- answer
                    storedBytes <- storedBytes + if (packed) ncol(a) * width / 8L else length(basis)
                    cappedBytes <- cappedBytes + keep * ncol(a)
                    fullBytes <- fullBytes + length(oracle$basis)
                    cases <- cases + 1L
                }
            }
        }
    }
    if (!is.null(output)) saveRDS(results, output)
    cat(sprintf("Passed %d sampled-basis cases and %d dependency checks (native and simulated 32-bit masks).\n", cases, cases * 5L))
    cat(sprintf("Stored basis bytes across fixtures: %d; capped byte basis: %d; full byte basis: %d.\n",
                storedBytes, cappedBytes, fullBytes))
    if (packed) cat("Packed storage uses sizeof(mask) bytes per relation; low nullity can use more bytes than the capped byte basis.\n")
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 2L)
main(if (length(args)) args[[1L]] else ".", if (length(args) == 2L) args[[2L]] else NULL)
