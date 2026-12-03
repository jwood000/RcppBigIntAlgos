context("testing empty inputs")

test_that("supported empty inputs return canonical empty bigz vectors", {
    emptyBigz <- gmp::as.bigz(integer(0))
    inputs <- list(
        numeric = numeric(0), integer = integer(0), logical = logical(0),
        character = character(0), bigz = emptyBigz, rawBigz = unclass(emptyBigz)
    )

    for (input in inputs) {
        expect_identical(quadraticSieve(input), emptyBigz)
        for (fun in list(primeFactorizeBig, divisorsBig)) {
            for (named in c(FALSE, TRUE)) {
                expect_identical(fun(input, namedList = named), emptyBigz)
            }
        }
    }
})

test_that("positive unit factorizations retain canonical empty bigz results", {
    emptyBigz <- gmp::as.bigz(integer(0))
    expect_identical(primeFactorizeBig(1L), emptyBigz)
    expect_identical(quadraticSieve(1L), emptyBigz)
})

test_that("computation options preserve the empty-input result", {
    emptyBigz <- gmp::as.bigz(integer(0))
    for (input in list(integer(0), emptyBigz)) {
        expect_identical(quadraticSieve(input, showStats = TRUE, nThreads = 2L),
                         emptyBigz)
        for (fun in list(primeFactorizeBig, divisorsBig)) {
            expect_identical(fun(
                input, namedList = TRUE, showStats = TRUE,
                skipPolRho = TRUE, skipECM = TRUE, nThreads = 2L
            ), emptyBigz)
        }
    }
})

test_that("empty inputs still validate computation options", {
    input <- integer(0)
    for (fun in list(primeFactorizeBig, quadraticSieve, divisorsBig)) {
        expect_error(fun(input, showStats = "TRUE"),
                     "Only logical values are supported for showStats")
        expect_error(fun(input, nThreads = 0L),
                     "nThreads must be a positive whole number")
    }
    for (fun in list(primeFactorizeBig, divisorsBig)) {
        expect_error(fun(input, skipPolRho = NA), "skipPolRho cannot be NA or NaN")
        expect_error(fun(input, skipECM = "TRUE"),
                     "Only logical values are supported for skipECM")
    }
})
