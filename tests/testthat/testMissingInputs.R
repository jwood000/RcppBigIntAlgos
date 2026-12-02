context("testing missing input validation")

test_that("scalar integer and logical missing values are rejected", {
    for (fun in list(primeFactorizeBig, quadraticSieve, divisorsBig)) {
        expect_error(fun(NA_integer_), "^n cannot be NA or NaN$")
        expect_error(fun(NA), "^n cannot be NA or NaN$")
    }
})

test_that("other scalar and vector missing-value errors are preserved", {
    scalarInputs <- list(NA_real_, NaN, NA_character_, gmp::as.bigz(NA))
    vectorInputs <- list(
        c(NA_integer_, 6L), c(6L, NA_integer_),
        c(NA, TRUE), c(TRUE, NA),
        c(NA_real_, 6), c(6, NA_real_),
        c(NaN, 6), c(6, NaN),
        c(NA_character_, "6"), c("6", NA_character_),
        gmp::as.bigz(c(NA_integer_, 6L)),
        gmp::as.bigz(c(6L, NA_integer_))
    )

    for (fun in list(primeFactorizeBig, quadraticSieve, divisorsBig)) {
        for (input in scalarInputs) {
            expect_error(fun(input), "^n cannot be NA or NaN$")
        }
        for (input in vectorInputs) {
            expect_error(fun(input), "^Each element in v cannot be NA or NaN$")
        }
    }
})

test_that("valid integers and logical inputs keep their existing behavior", {
    # The lowest nonmissing integer is adjacent to the NA_INTEGER sentinel.
    maxInt <- .Machine$integer.max
    values <- c(-maxInt, -6L, 1L, 6L, maxInt)
    factors <- lapply(list(
        c(-1L, maxInt), c(-1L, 2L, 3L), integer(0), c(2L, 3L), maxInt
    ), gmp::as.bigz)
    divisors <- lapply(list(
        c(-maxInt, -1L, 1L, maxInt), c(-6L, -3L, -2L, -1L, 1L, 2L, 3L, 6L),
        1L, c(1L, 2L, 3L, 6L), c(1L, maxInt)
    ), gmp::as.bigz)

    for (name in c("primeFactorizeBig", "quadraticSieve", "divisorsBig")) {
        fun <- get(name)
        expected <- if (name == "divisorsBig") divisors else factors
        for (i in seq_along(values)) {
            expect_equal(fun(values[i]), expected[[i]])
        }
        expect_equal(fun(values), expected)
        expect_equal(fun(TRUE), expected[[3L]])
        expect_equal(fun(c(TRUE, TRUE)), rep(expected[3L], 2L))
        expect_error(fun(0L), "Cannot factorize 0")
        expect_error(fun(FALSE), "Cannot factorize 0")
    }
})
