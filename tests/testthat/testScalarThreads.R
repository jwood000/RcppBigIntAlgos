context("testing scalar thread-count conversion")

test_that("thread counts reject nonfinite and oversized numeric inputs safely", {
    rangeError <- "The abs value of nThreads must be less than or equal to 2147483647"
    cases <- list(
        list(Inf, rangeError),
        list(.Machine$double.xmax, rangeError),
        list(2^63, rangeError),
        list(2^53, rangeError),
        list(2147483648, rangeError),
        list(2147483647.5, "nThreads must be a whole number"),
        list(1.5, "nThreads must be a whole number"),
        list(-Inf, "nThreads must be a positive whole number"),
        list(-.Machine$double.xmax, "nThreads must be a positive whole number"),
        list(0, "nThreads must be a positive whole number"),
        list(FALSE, "nThreads must be a positive whole number"),
        list(NA_real_, "nThreads cannot be NA or NaN"),
        list(NA_integer_, "nThreads cannot be NA or NaN"),
        list(NA, "nThreads cannot be NA or NaN"),
        list(NaN, "nThreads cannot be NA or NaN")
    )
    for (fun in list(primeFactorizeBig, quadraticSieve, divisorsBig)) {
        for (case in cases) {
            message <- tryCatch({fun(6, nThreads = case[[1L]]); NULL},
                error = function(e) conditionMessage(e))
            expect_identical(message, case[[2L]])
        }
    }
})

test_that("valid scalar thread counts preserve factorization results", {
    for (name in c("primeFactorizeBig", "quadraticSieve", "divisorsBig")) {
        fun <- get(name)
        expected <- gmp::as.bigz(if (name == "divisorsBig") c(1, 2, 3, 6) else c(2, 3))
        # This small input completes before worker allocation, allowing the
        # converter's accepted upper boundary to be tested without huge pools.
        for (threads in list(1, 1L, TRUE, 2, 2L, .Machine$integer.max)) {
            expect_equal(fun(6, nThreads = threads), expected)
        }
    }
})
