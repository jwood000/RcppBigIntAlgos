context("testing divisorsBig")

test_that("divisorsBig generates correct numbers", {
    options(scipen = 999)
    expect_equal(length(divisorsBig(1:100)), 100)
    expect_equal(divisorsBig(2), c(1, 2))
    expect_equal(divisorsBig(1), 1)
    expect_equal(divisorsBig(-10), c(-10, -5, -2, -1, 1, 2, 5, 10))
    expect_equal(divisorsBig(1000), c(1,2,4,5,8,10,20,
                                       25,40,50,100,125,
                                       200,250,500,1000))
    expect_equal(divisorsBig(1000, TRUE), c(1,2,4,5,8,10,20,
                                             25,40,50,100,125,
                                             200,250,500,1000))

    ## Need to test stdThreadMax as well
    expect_true(is.integer(stdThreadMax()))

    ## Test Names
    expect_equal(
        as.integer(names(divisorsBig(100, namedList = TRUE))), integer(0)
    )
    expect_equal(as.numeric(names(divisorsBig((10^12):(10^12 + 100),
                                                 namedList = TRUE))),
                 (10^12):(10^12 + 100))
})

test_that("divisorsBig handles signed units across supported input types", {
    inputs <- list(
        numeric = c(-1, 1, 0),
        integer = c(-1L, 1L, 0L),
        character = c("-1", "1", "0"),
        bigz = gmp::as.bigz(c(-1, 1, 0))
    )

    for (input in inputs) {
        negative <- divisorsBig(input[1])
        positive <- divisorsBig(input[2])

        expect_s3_class(negative, "bigz")
        expect_equal(negative, gmp::as.bigz(c(-1, 1)))
        expect_s3_class(positive, "bigz")
        expect_equal(positive, gmp::as.bigz(1))
        expect_error(divisorsBig(input[3]), "Cannot factorize 0")
        expect_error(divisorsBig(input), "Cannot factorize 0")
    }
})

test_that("divisorsBig preserves signed unit results in vectors and named lists", {
    values <- c(-6, -1, 1, 6, -1)
    inputs <- list(values, as.integer(values), as.character(values),
                   gmp::as.bigz(values))
    expected <- lapply(list(
        c(-6, -3, -2, -1, 1, 2, 3, 6),
        c(-1, 1), 1, c(1, 2, 3, 6), c(-1, 1)
    ), gmp::as.bigz)

    for (input in inputs) {
        actual <- divisorsBig(input)
        expect_equal(actual, expected)
        expect_true(all(vapply(actual, inherits, logical(1), "bigz")))

        named <- divisorsBig(input, namedList = TRUE)
        expect_identical(names(named), as.character(values))
        expect_equal(unname(named), expected)
    }
})

test_that("divisorsBig handles negative one with factorization options", {
    capture.output(result <- divisorsBig(
        -1, namedList = TRUE, showStats = TRUE,
        skipPolRho = TRUE, skipECM = TRUE, nThreads = 2L
    ))

    expect_s3_class(result, "bigz")
    expect_equal(result, gmp::as.bigz(c(-1, 1)))
    expect_null(names(result))
})

test_that("divisorsBig preserves exact signed prime-power divisors", {
    # Odd values above 2^53 must retain their exact GMP representation.
    powers <- gmp::as.bigz(3L)^(0:40)
    value <- powers[length(powers)]

    expect_equal(divisorsBig(value), powers)
    expect_equal(divisorsBig(-value), c(-rev(powers), powers))
})

test_that("divisorsBig preserves serialization across magnitude-word boundaries", {
    powers <- gmp::as.bigz(2L)^(0:65)
    for (exponent in c(31L, 32L, 33L, 63L, 64L, 65L)) {
        positive <- powers[seq_len(exponent + 1L)]
        value <- positive[length(positive)]
        expect_identical(divisorsBig(value), positive)
        expect_identical(divisorsBig(-value), c(-rev(positive), positive))
    }
})

test_that("divisorsBig preserves sorted multi-prime divisors and exact names", {
    # Three prime factors exercise the power temporary and merging. The
    # later primes create 35 (odd) and 4 (even) sorted sections, respectively.
    exponents <- expand.grid(two = 0:4, three = 0:34, five = 0:3)
    positive <- sort(
        gmp::as.bigz(2L)^exponents$two *
        gmp::as.bigz(3L)^exponents$three *
        gmp::as.bigz(5L)^exponents$five
    )
    value <- gmp::as.bigz(2L)^4 * gmp::as.bigz(3L)^34 * gmp::as.bigz(5L)^3
    negative <- c(-rev(positive), positive)

    expect_equal(divisorsBig(value), positive)
    expect_equal(divisorsBig(-value), negative)

    values <- c(-value, value, -value)
    expected <- list(negative, positive, negative)
    expect_equal(divisorsBig(values), expected)
    named <- divisorsBig(values, namedList = TRUE)
    expect_identical(names(named), as.character(values))
    expect_equal(unname(named), expected)
})

test_that("divisorsBig handles squarefree and mixed-multiplicity inputs", {
    # 30 = 2*3*5 and 30870 = 2*3^2*5*7^3 include exponent-one groups
    # between repeated powers. Enumerate divisors independently of factorization.
    for (value in c(30L, 30870L)) {
        candidates <- seq_len(value)
        positive <- gmp::as.bigz(candidates[value %% candidates == 0L])

        expect_equal(divisorsBig(value), positive)
        expect_equal(divisorsBig(-value), c(-rev(positive), positive))
    }
})

test_that("divisorsBig generates correct numbers with multiple threads", {
    capture.output(test1 <- nextprime(urand.bigz(2, 82, 8191)),
                   file = nullfile())
    expect_equal(prod(divisorsBig(prod(test1), nThreads = 2,
                                  skipECM = TRUE, skipPolRho = TRUE)),
                 prod(test1)^2)

    capture.output(test2 <- nextprime(urand.bigz(2, 83, 8191)),
                   file = nullfile())
    expect_equal(prod(divisorsBig(prod(test2), nThreads = 2,
                                  skipECM = TRUE, skipPolRho = TRUE)),
                 prod(test2)^2)

    capture.output(test3 <- nextprime(urand.bigz(2, 84, 8191)),
                   file = nullfile())
    expect_equal(prod(divisorsBig(prod(test3), nThreads = 2,
                                  skipECM = TRUE, skipPolRho = TRUE)),
                 prod(test3)^2)

    capture.output(test4 <- nextprime(urand.bigz(2, 85, 8191)),
                   file = nullfile())
    expect_equal(prod(divisorsBig(prod(test4), nThreads = 2,
                                  skipECM = TRUE, skipPolRho = TRUE)),
                 prod(test4)^2)

    capture.output(test5 <- nextprime(urand.bigz(2, 86, 8191)),
                   file = nullfile())
    expect_equal(prod(divisorsBig(prod(test5), nThreads = 2,
                                  skipECM = TRUE, skipPolRho = TRUE)),
                 prod(test5)^2)
})

test_that("divisorsBig produces appropriate error messages", {
    expect_error(divisorsBig(0), "Cannot factorize 0")
    expect_error(divisorsBig(1234567, skipPolRho = "T"),
                 "Only logical values are supported for skipPolRho")
    expect_error(divisorsBig(1234567, skipECM = "T"),
                 "Only logical values are supported for skipECM")
    expect_error(divisorsBig(1234567, nThreads = "9"),
                 "nThreads must be of type numeric or integer")
    expect_error(divisorsBig(1234567, nThreads = 3.5),
                 "nThreads must be a whole number")
})

test_that("divisorsBig rejects unrepresentable divisor counts before allocation", {
    # Each distinct prime doubles the count. Cover the signed int header and
    # counts that previously wrapped on 32-bit and 64-bit size_t platforms.
    primes <- gmp::as.bigz(c(2L, seq.int(3L, 311L, 2L)))
    primes <- primes[gmp::isprime(primes) > 0L]
    for (count in c(31L, 32L, 64L)) {
        expect_error(divisorsBig(prod(primes[seq_len(count)])),
                     "divisor result is too large to represent")
    }
    expect_error(divisorsBig(-prod(primes[seq_len(30L)])),
                 "divisor result is too large to represent")
})
