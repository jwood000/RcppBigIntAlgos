# Manual development checks; not invoked by R CMD check or CI.
# Rscript --vanilla .github/development/test-solution-search.R [source-root]

main <- function(root) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    source <- readLines(file.path(root, "src", "SolutionSearch.cpp"))
    bits <- grep("^std::vector<std::uint8_t> MyIntToBit\\(", source)
    afterBits <- grep("^void ProcessFreeMat\\(", source)
    first <- grep("^void GetSolution\\(", source)
    after <- grep("^void SolutionSearch\\(", source)
    stopifnot(length(bits) <= 1L, length(afterBits) == 1L,
              length(first) == 1L, length(after) == 1L,
              all(bits < afterBits), afterBits < first, first < after)
    # Compile the production helper unchanged; the R oracle below uses
    # matrix multiplication and column sums instead of copying their loops.
    helper <- source[seq.int(first, after - 1L)]
    legacySignature <- any(grepl("std::size_t lenFree,", helper, fixed = TRUE))
    # Retain compatibility with snapshots from before direct mask traversal.
    if (length(bits)) helper <- c(source[seq.int(bits, afterBits - 1L)], helper)
    wrapper <- '
[[cpp11::register]]
int solution_mask_bits() {
    return std::numeric_limits<unsigned long>::digits;
}

[[cpp11::register]]
cpp11::writable::list run_solution_search(
    cpp11::integers basis, cpp11::integers exponents, int rows,
    cpp11::strings base, cpp11::strings values,
    std::string modulus, std::string mask
) {
    const std::size_t columns = base.size() + 1;
    if (rows <= 0 || basis.size() % rows != 0 || values.size() != rows ||
        exponents.size() != rows * columns) {
        cpp11::stop("Invalid solution-search fixture dimensions");
    }
    const std::size_t width = basis.size() / rows;
    const mpz_class selection(mask), n(modulus);
    if (!mpz_fits_ulong_p(selection.get_mpz_t()) ||
        (selection > 0 && mpz_sizeinbase(selection.get_mpz_t(), 2) > width)) {
        cpp11::stop("Fixture selection exceeds the production mask width");
    }
    std::vector<std::uint8_t> freeMat(basis.size()), mat(exponents.size());
    for (R_xlen_t i = 0; i < basis.size(); ++i) {
        if (basis[i] < 0 || basis[i] > 1) cpp11::stop("Basis is not binary");
        freeMat[i] = basis[i];
    }
    for (R_xlen_t i = 0; i < exponents.size(); ++i) {
        if (exponents[i] < 0 || exponents[i] > 255) cpp11::stop("Invalid exponent");
        mat[i] = exponents[i];
    }
    std::vector<std::size_t> freeVariables(width);
    std::iota(freeVariables.begin(), freeVariables.end(), 0);
    std::vector<mpz_class> primes, interval;
    for (auto value : base) primes.emplace_back(std::string(value));
    for (auto value : values) interval.emplace_back(std::string(value));
    std::vector<mpz_class> factors = {101, 103, 107, 109, 113, 127};
    std::vector<char> res(3, 1);
    GetSolution(freeMat, mat, freeVariables, primes, interval, factors, n,
                rows, columns, selection.get_ui(), 1, res);
    cpp11::writable::strings outFactors(factors.size());
    cpp11::writable::integers outResult(res.size());
    for (std::size_t i = 0; i < factors.size(); ++i) outFactors[i] = factors[i].get_str();
    for (std::size_t i = 0; i < res.size(); ++i) outResult[i] = res[i];
    using namespace cpp11::literals;
    return {"factors"_nm = outFactors, "result"_nm = outResult};
}
'
    if (legacySignature) wrapper <- sub("selection.get_ui(), 1, res);",
        "selection.get_ui(), width, 1, res);", wrapper, fixed = TRUE)
    code <- paste(c('#include <cpp11.hpp>', '#include <gmpxx.h>',
                    '#include <cstdint>', '#include <limits>',
                    '#include <numeric>', '#include <vector>', helper, wrapper),
                  collapse = "\n")
    oldLibs <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(oldLibs)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = oldLibs), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX14")

    count <- 0L
    successes <- failures <- 0L
    check <- function(basis, exponents, base, values, n, mask) {
        basis <- as.matrix(basis)
        exponents <- as.matrix(exponents)
        n <- gmp::as.bigz(n)
        values <- gmp::as.bigz(values)
        base <- gmp::as.bigz(base)
        mask <- gmp::as.bigz(mask)
        selected <- integer(nrow(basis))
        remaining <- mask
        for (i in seq_along(selected)) {
            selected[i] <- as.integer(remaining %% 2L)
            remaining <- remaining %/% 2L
        }
        stopifnot(remaining == 0)
        chosen <- as.vector(crossprod(selected, basis)) %% 2L != 0
        expected <- list(factors = as.character(c(101, 103, 107, 109, 113, 127)),
                         result = c(1L, 0L, 1L))
        totals <- colSums(exponents[chosen, , drop = FALSE])
        if (any(chosen) && all(totals %% 2L == 0)) {
            x <- prod(values[chosen]) %% n
            y <- prod(base^as.integer(totals[-1L] / 2L)) %% n
            pair <- c(gmp::gcd.bigz(x - y, n), gmp::gcd.bigz(x + y, n))
            if (all(pair > 1L)) {
                expected$factors[3:4] <- as.character(pair[order(as.integer(pair))])
                expected$result[2L] <- 1L
            }
        }
        actual <- native$run_solution_search(
            as.integer(t(basis)), as.integer(t(exponents)), nrow(exponents),
            as.character(base), as.character(values), as.character(n),
            as.character(mask)
        )
        stopifnot(identical(actual, expected))
        count <<- count + 1L
        if (expected$result[2L]) successes <<- successes + 1L else
            failures <<- failures + 1L
        invisible(actual)
    }

    # 10^2 and 32^2 are both 23 modulo 77. Selecting both produces 7 and 11;
    # one row has odd parity, and two copies of 10 give only a trivial split.
    exponents <- rbind(c(0L, 1L, 0L), c(0L, 1L, 0L))
    for (values in list(c(10L, 32L), c(10L, 10L))) {
        for (basis in list(diag(2L), rbind(c(1L, 1L), c(1L, 0L)),
                           matrix(1L, 2L, 2L), matrix(0L, 2L, 2L))) {
            for (mask in 0:3) check(basis, exponents, c(23, 37), values, 77, mask)
        }
    }

    # Empty products must leave y = 1; skipped columns can also precede
    # and follow an active factor without affecting reconstruction.
    zero <- check(matrix(1L, 1L, 1L), matrix(0L, 1L, 4L),
                  c(11, 19, 29), 6, 35, 1)
    stopifnot(identical(zero$factors[3:4], c("5", "7")))
    mixed <- check(diag(2L), rbind(c(0L, 0L, 1L, 0L), c(0L, 0L, 1L, 0L)),
                   c(37, 23, 41), c(10, 32), 77, 3)
    stopifnot(identical(mixed$factors[3:4], c("7", "11")))

    # A useful dependency with exponent sum 510 catches accidental byte
    # accumulation or parity-only reconstruction. Extra columns stay zero.
    highValues <- gmp::as.bigz(c(10, 32)) * gmp::as.bigz(23)^127L %% 77L
    high <- check(diag(2L), rbind(c(0L, 255L, 0L, 0L), c(0L, 255L, 0L, 0L)),
                  c(23, 37, 41), highValues, 77, 3)
    stopifnot(identical(high$factors[3:4], c("7", "11")))

    # All generated rows are valid congruences modulo 221. Here -1 and every
    # factor-base entry have square roots, so odd sign exponents are valid too.
    base <- c(43L, 53L, 101L, 103L, 127L)
    residues <- c(220L, base)
    roots <- vapply(residues, function(value)
        which((1:220)^2 %% 221L == value)[1L], integer(1))
    stopifnot(!anyNA(roots), all(roots^2 %% 221L == residues))
    makeValues <- function(exponents) {
        vapply(seq_len(nrow(exponents)), function(i) {
            scale <- if (i %% 2L) 1L else 103L # Two distinct square roots of 1.
            as.character(prod(gmp::as.bigz(roots)^exponents[i, ]) * scale %% 221L)
        }, character(1))
    }
    # Distinct exponent rows and two negative signs yield a useful
    # dependency; taking every exponent from the first row is incorrect.
    signed <- rbind(c(1L, 255L, 254L, 253L, 252L, 0L),
                    c(1L, 253L, 252L, 255L, 254L, 0L))
    for (mask in 0:3) {
        result <- check(diag(2L), signed, base, makeValues(signed), 221, mask)
        if (mask == 3L) stopifnot(identical(result$factors[3:4], c("13", "17")))
    }
    for (rows in c(1L, 3L, 7L, 17L)) {
        exponents <- matrix(rep(c(0L, 1L, 2L, 3L, 254L, 255L), length.out = rows * 6L),
                            nrow = rows, byrow = TRUE)
        exponents[, 1L] <- seq_len(rows) %% 2L
        exponents[, 6L] <- 0L
        # Deterministic overlapping basis rows exercise XOR cancellation and
        # both tall and wide layouts without random-version dependencies.
        basis <- outer(1:5, seq_len(rows), function(i, j) (i * j + i + j) %% 3L == 0)
        for (mask in 0:31) check(basis, exponents, base, makeValues(exponents), 221, mask)
    }

    # Preserve the current unsigned-long sampling boundary: higher basis rows
    # exist but are unselected, including on platforms with 32-bit long.
    width <- native$solution_mask_bits()
    basis <- diag(width + 3L)
    exponents <- matrix(0L, width + 3L, 2L)
    exponents[c(1L, width), 2L] <- 1L
    values <- rep(1L, width + 3L)
    values[c(1L, width)] <- c(10L, 32L)
    masks <- c(gmp::as.bigz(0), 1, gmp::as.bigz(2)^(width - 1L),
               gmp::as.bigz(2)^(width - 1L) + 1L, gmp::as.bigz(2)^width - 1L)
    for (mask in as.character(masks)) {
        check(basis, exponents, 23, values, 77, mask)
    }
    stopifnot(successes > 0L, failures > 0L)
    cat(sprintf("All %d native solution-search cases passed (%d useful, %d rejected/trivial).\n",
                count, successes, failures))
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
