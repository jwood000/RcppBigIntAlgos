context("testing primeFactorizeBig")

test_that("primeFactorizeBig generates correct numbers", {
    options(scipen = 999)
    expect_equal(length(primeFactorizeBig(1:100)), 100)
    expect_equal(primeFactorizeBig(2), 2)
    expect_equal(length(primeFactorizeBig(1)), 0)
    expect_equal(primeFactorizeBig(-10), c(-1, 2, 5))
    expect_equal(primeFactorizeBig(1000), c(2, 2, 2, 5, 5, 5))
    expect_equal(primeFactorizeBig(1000, TRUE), c(2, 2, 2, 5, 5, 5))

    n5 <- gmp::as.bigz("94968915845307373740134800567566911")
    out <- c(gmp::as.bigz("216366620575959221"),
             gmp::as.bigz("438925910071081891"))
    expect_equal(primeFactorizeBig(n5), out)

    ## Test Names
    expect_equal(
        as.integer(names(primeFactorizeBig(100, namedList = TRUE))),
        integer(0)
    )
    expect_equal(
        as.numeric(names(primeFactorizeBig((10^12):(10^12 + 100),
                                           namedList = TRUE))),
        (10^12):(10^12 + 100)
    )
})

test_that("primeFactorizeBig handles prime residuals and powers with either strategy", {
    prime <- as.bigz(2)^127L - 1L
    cases <- list(list(prime, prime),
                  list(72L * prime, c(as.bigz(c(2, 2, 2, 3, 3)), prime)),
                  list(-72L * prime, c(as.bigz(c(-1, 2, 2, 2, 3, 3)), prime)),
                  list(prime^2L, rep(prime, 2L)))

    for (skipRho in c(FALSE, TRUE)) for (skipECM in c(FALSE, TRUE)) {
        for (case in cases) {
            factors <- primeFactorizeBig(case[[1L]], skipPolRho = skipRho,
                                         skipECM = skipECM)
            expect_identical(factors, case[[2L]])
            expect_identical(prod(factors), case[[1L]])
        }
    }
})

test_that("primeFactorizeBig preserves multiplicities in extended Pollard rho", {
    ## This base survives the initial rho budget and is large enough to
    ## trigger extended rho after perfect-power extraction.
    primes <- as.bigz(c(
        "100000000003",
        "100000000000000000000000000000000000000000000000000000000000000049"
    ))
    base <- prod(primes)

    for (power in c(1L, 2L, 3L, 6L)) {
        n <- base^power
        factors <- primeFactorizeBig(n)
        expected <- rep(primes, each = power)
        info <- paste("power =", power)

        expect_equal(factors, expected, info = info)
        expect_true(prod(factors) == n, info = info)
    }

    ## Factors removed before power extraction keep their own multiplicities.
    smallFactors <- as.bigz(c(2, 2, 2, 3, 3))
    n <- prod(smallFactors) * base^3L
    factors <- primeFactorizeBig(n)

    expect_equal(factors, c(smallFactors, rep(primes, each = 3L)))
    expect_true(prod(factors) == n)
})

test_that("primeFactorizeBig generates correct numbers with elliptic curve", {
    capture.output(test1 <- nextprime(urand.bigz(10, 40, 123)),
                   file = nullfile())
    expect_equal(primeFactorizeBig(prod(test1), nThreads = 2,
                                   skipECM = FALSE, skipPolRho = TRUE),
                 test1[order(asNumeric(test1))])

    capture.output(test2 <- nextprime(urand.bigz(15, 40, 321)),
                   file = nullfile())
    expect_equal(primeFactorizeBig(prod(test2), nThreads = 2,
                                   skipECM = FALSE, skipPolRho = TRUE),
                 test2[order(asNumeric(test2))])
})

test_that("primeFactorizeBig preserves exact ECM factors in serial and parallel", {
    ## This fixed 25-digit input survives the initial bounded rho pass and
    ## reaches ECM even though skipPolRho disables only extended rho.
    expected <- as.bigz(c("1000000000039", "1000000000061"))
    input <- prod(expected)

    for (threads in c(1L, 2L, 8L)) {
        factors <- primeFactorizeBig(input, nThreads = threads,
                                     skipPolRho = TRUE, skipECM = FALSE)
        expect_identical(factors, expected)
        expect_identical(prod(factors), input)
    }
})

test_that("primeFactorizeBig generates correct numbers with multiple threads", {
    capture.output(test <- nextprime(urand.bigz(2, 82, 8191)),
                   file = nullfile())
    expect_equal(primeFactorizeBig(prod(test), nThreads = 2,
                                   skipECM = TRUE, skipPolRho = TRUE),
                 test[order(asNumeric(test))])
})

test_that("primeFactorizeBig produces appropriate error messages", {
    expect_error(primeFactorizeBig(0), "Cannot factorize 0")
    expect_error(primeFactorizeBig(1234567, skipPolRho = "T"),
                 "Only logical values are supported for skipPolRho")
    expect_error(primeFactorizeBig(1234567, skipECM = "T"),
                 "Only logical values are supported for skipECM")
})
