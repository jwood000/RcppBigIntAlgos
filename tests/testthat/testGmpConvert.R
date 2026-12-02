context("testing GMP input conversion")

test_that("bigz headers are validated before allocating input vectors", {
    invalidHeaders <- c(lapply(0:3, raw), list(
        writeBin(-1L, raw(), size = 4L)
    ))
    invalidCounts <- list(
        writeBin(.Machine$integer.max, raw(), size = 4L),
        writeBin(c(.Machine$integer.max, 1L), raw(), size = 4L),
        writeBin(c(5L, 1L, 1L, 3L), raw(), size = 4L)
    )

    for (fun in list(primeFactorizeBig, quadraticSieve, divisorsBig)) {
        for (input in invalidHeaders) {
            expect_error(fun(input), "invalid bigz header")
            expect_error(fun(structure(input, class = "bigz")),
                         "invalid bigz header")
        }
        for (input in invalidCounts) {
            expect_error(fun(input), "invalid bigz payload")
        }
    }
})

test_that("bigz records reject truncated metadata and magnitudes", {
    scalar <- unclass(gmp::as.bigz(6L))
    vector <- unclass(gmp::as.bigz(c(6L, 10L)))
    multiword <- unclass(gmp::as.bigz("4294967296"))

    # Keep the element count, then truncate every byte position in the
    # scalar record and in the first/later records of the vector.
    scalarCuts <- lapply(4L:(length(scalar) - 1L), function(n) {
        structure(scalar[seq_len(n)], class = "bigz")
    })
    vectorCuts <- lapply(4L:(length(vector) - 1L), function(n) {
        vector[seq_len(n)]
    })
    oversized <- list(
        writeBin(c(1L, .Machine$integer.max, 1L, 1L), raw(), size = 4L),
        writeBin(c(2L, 1L, 1L, 6L, .Machine$integer.max, 1L, 1L),
                 raw(), size = 4L)
    )
    inputs <- c(scalarCuts, vectorCuts, oversized,
                list(multiword[-length(multiword)]))

    for (fun in list(primeFactorizeBig, quadraticSieve, divisorsBig)) {
        for (input in inputs) {
            expect_error(fun(input), "invalid bigz payload")
        }
    }
})

test_that("bigz sign codes and missing-value records are checked", {
    invalidSigns <- lapply(c(-2L, 2L), function(sign) {
        structure(writeBin(c(1L, 1L, sign, 6L), raw(), size = 4L),
                  class = "bigz")
    })
    invalidLaterSigns <- lapply(c(-2L, 2L), function(sign) {
        writeBin(c(2L, 1L, 1L, 6L, 1L, sign, 10L), raw(), size = 4L)
    })
    missing <- list(
        gmp::as.bigz(NA_integer_),
        gmp::as.bigz(c(NA_integer_, 6L)),
        gmp::as.bigz(c(6L, NA_integer_))
    )

    for (fun in list(primeFactorizeBig, quadraticSieve, divisorsBig)) {
        for (input in c(invalidSigns, invalidLaterSigns)) {
            expect_error(fun(input), "invalid bigz payload")
        }
        # NA records contain only their word-count marker, with no sign
        # or magnitude. They must retain the missing-input error.
        for (input in missing) {
            expect_error(fun(input), "cannot be NA or NaN")
        }
        expect_error(fun(gmp::as.bigz(0)), "Cannot factorize 0")
        expect_error(fun(gmp::as.bigz(c(6, 0))), "Cannot factorize 0")
    }
})

test_that("zero sign codes retain the existing nonnegative magnitude behavior", {
    # For compatibility, sign 0 leaves a nonzero magnitude positive, just
    # like sign 1. This check deliberately does not require canonical signs.
    scalar <- writeBin(c(1L, 1L, 0L, 6L), raw(), size = 4L)
    vector <- writeBin(c(2L, 1L, 0L, 6L, 1L, 0L, 10L), raw(), size = 4L)

    for (fun in list(primeFactorizeBig, quadraticSieve, divisorsBig)) {
        for (input in list(scalar, structure(scalar, class = "bigz"))) {
            expect_equal(fun(input), fun(gmp::as.bigz(6L)))
        }
        for (input in list(vector, structure(vector, class = "bigz"))) {
            expect_equal(fun(input), fun(gmp::as.bigz(c(6L, 10L))))
        }
    }
})

test_that("bigz decoding uses encoded lengths for padded records", {
    scalar <- writeBin(c(1L, 2L, 1L, 0L, 6L), raw(), size = 4L)
    # Encode -1 and 3, with an extra leading zero magnitude word in -1.
    vector <- writeBin(c(2L, 2L, -1L, 0L, 1L, 1L, 1L, 3L),
                       raw(), size = 4L)
    canonical <- gmp::as.bigz(c(-1L, 3L))
    # Encode zero with two magnitude words, then 6. The complete vector is
    # decoded before factorization rejects zero. A normalized-length cursor
    # would read the extra zero word as the next record's NA marker instead.
    zeroVector <- writeBin(c(2L, 2L, 0L, 0L, 0L, 1L, 1L, 6L),
                           raw(), size = 4L)

    for (fun in list(primeFactorizeBig, quadraticSieve, divisorsBig)) {
        for (input in list(scalar, structure(scalar, class = "bigz"))) {
            expect_equal(fun(input), fun(gmp::as.bigz(6L)))
        }
        for (input in list(vector, structure(vector, class = "bigz"))) {
            # The expected values come from canonical encoding: gmp's own
            # conversion of padded vectors is not a reliable oracle here.
            expect_equal(fun(input), fun(canonical))
        }
        for (input in list(zeroVector, structure(zeroVector, class = "bigz"))) {
            expect_error(fun(input), "Cannot factorize 0")
        }
    }

    for (fun in list(primeFactorizeBig, divisorsBig)) {
        actual <- fun(structure(vector, class = "bigz"), namedList = TRUE)
        expect_identical(names(actual), c("-1", "3"))
        expect_equal(unname(actual), fun(canonical))
    }
})

test_that("signed multiword bigz inputs retain exact values", {
    # 3^34 is odd and above 2^53, so conversion through double would lose
    # precision. Its factorization and divisors are inexpensive and known.
    values <- gmp::as.bigz(c("-16677181699666569", "16677181699666569"))
    factors <- gmp::as.bigz(rep(3L, 34L))
    divisors <- gmp::as.bigz(3L)^(0:34)
    expectedFactors <- list(c(gmp::as.bigz(-1L), factors), factors)
    expectedDivisors <- list(c(-rev(divisors), divisors), divisors)

    for (fun in list(primeFactorizeBig, quadraticSieve)) {
        expect_equal(fun(values), expectedFactors)
        expect_equal(fun(unclass(values)), expectedFactors)
        for (i in seq_along(expectedFactors)) {
            expect_equal(fun(values[i]), expectedFactors[[i]])
        }
    }
    expect_equal(divisorsBig(values), expectedDivisors)
    expect_equal(divisorsBig(unclass(values)), expectedDivisors)
    for (i in seq_along(expectedDivisors)) {
        expect_equal(divisorsBig(values[i]), expectedDivisors[[i]])
    }
    for (fun in list(primeFactorizeBig, divisorsBig)) {
        expect_identical(names(fun(values, namedList = TRUE)),
                         c("-16677181699666569", "16677181699666569"))
    }
})

test_that("valid empty encodings and trailing bytes remain accepted", {
    empty <- gmp::as.bigz(integer(0))
    scalar <- unclass(gmp::as.bigz(6L))
    vector <- unclass(gmp::as.bigz(c(-6L, 10L)))

    for (fun in list(primeFactorizeBig, quadraticSieve, divisorsBig)) {
        for (input in list(empty, unclass(empty))) {
            actual <- fun(input)
            # The existing empty-input result has uninitialized contents;
            # preserve its type/length only for this decoding fix. This
            # separate defect is tracked in DEFERRED_ISSUES.md and these
            # assertions should change when empty-input behavior is fixed.
            expect_type(actual, "integer")
            expect_length(actual, 1L)
        }
        expect_equal(fun(c(scalar, as.raw(c(255, 1, 2)))), fun(scalar))
        expect_equal(fun(c(vector, as.raw(c(255, 1, 2)))), fun(vector))
    }
})
