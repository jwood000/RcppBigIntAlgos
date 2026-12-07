context("testing vector conversion without changing inputs")

test_that("numeric vector conversion preserves values, order and attributes", {
    values <- c(-6, 1, 10, 12)
    factors <- lapply(list(c(-1, 2, 3), numeric(0), c(2, 5), c(2, 2, 3)),
                      gmp::as.bigz)
    divisors <- lapply(list(c(-6, -3, -2, -1, 1, 2, 3, 6), 1,
                           c(1, 2, 5, 10), c(1, 2, 3, 4, 6, 12)), gmp::as.bigz)
    inputs <- list(values, as.integer(values),
        setNames(values, letters[1:4]),
        setNames(as.integer(values), letters[1:4]),
        matrix(values, 2L, dimnames = list(c("a", "b"), c("c", "d"))),
        matrix(as.integer(values), 2L, dimnames = list(c("a", "b"), c("c", "d"))))

    for (name in c("primeFactorizeBig", "quadraticSieve", "divisorsBig")) {
        fun <- get(name)
        expected <- if (name == "divisorsBig") divisors else factors
        for (input in inputs) {
            # A separate binding shares the native buffer and cannot detect
            # mutation. Serialization makes an independent value/attribute copy.
            before <- unserialize(serialize(input, NULL))
            expect_equal(fun(input), expected)
            expect_identical(input, before)
            if (name != "quadraticSieve") {
                named <- fun(input, namedList = TRUE)
                expect_identical(names(named), c("-6", "1", "10", "12"))
                expect_equal(unname(named), expected)
                expect_identical(input, before)
            }
        }
        input <- structure(c(TRUE, TRUE), names = c("first", "second"))
        before <- unserialize(serialize(input, NULL))
        expect_equal(fun(input), rep(expected[2L], 2L))
        expect_identical(input, before)
    }
})

test_that("vector conversion errors preserve inputs and validation order", {
    missingError <- "Each element in v cannot be NA or NaN"
    wholeError <- "Each element in v must be a whole number"
    rangeError <- paste0("Number is too large for double precision. Consider ",
                        "using gmp::as.bigz or as.character for v")
    cases <- list(
        list(c(NA_real_, 6), missingError),
        list(c(6, NaN), missingError),
        list(c(NA_integer_, 6L), missingError),
        list(c(6L, NA_integer_), missingError),
        list(c(NA, TRUE), missingError),
        list(c(TRUE, NA), missingError),
        list(c(1.5, 6), wholeError),
        list(c(6, -1.5), wholeError),
        list(c(Inf, 6), rangeError),
        list(c(6, -Inf), rangeError),
        list(c(2^53, 6), rangeError),
        list(c(6, -2^53), rangeError),
        list(c(1.5, NA_real_), wholeError),
        list(c(NA_real_, 1.5), missingError),
        list(c(2^53, NA_real_), rangeError),
        list(c(FALSE, TRUE), "Cannot factorize 0"),
        list(c(TRUE, FALSE), "Cannot factorize 0")
    )
    for (fun in list(primeFactorizeBig, quadraticSieve, divisorsBig)) {
        for (case in cases) {
            input <- structure(case[[1L]], names = c("first", "second"))
            before <- unserialize(serialize(input, NULL))
            message <- tryCatch({ fun(input); NULL },
                                error = function(e) conditionMessage(e))
            expect_identical(message, case[[2L]])
            expect_identical(input, before)
        }
    }
})
