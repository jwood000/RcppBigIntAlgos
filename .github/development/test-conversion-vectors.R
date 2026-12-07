# Run from the repository root:
# Rscript --vanilla .github/development/test-conversion-vectors.R [source-root] [results.rds]
# Run this same runner against both source roots, then compare RDS files exactly.
main <- function(root, output = NULL) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    include <- function(...) sprintf('#include %s', encodeString(
        normalizePath(file.path(root, ...), winslash = "/", mustWork = TRUE),
        quote = '"'))
    script <- commandArgs(FALSE)
    script <- sub("^--file=", "", script[grepl("^--file=", script)])
    stopifnot(length(script) == 1L)
    wrapper <- readLines(file.path(dirname(script), "test-conversion-vectors.cpp"))
    code <- paste(c('#include <cpp11.hpp>',
        include("src", "GmpConvert.cpp"), include("src", "StdConvert.cpp"),
        include("src", "ConvertUtils.cpp"), wrapper), collapse = "\n")
    old <- Sys.getenv(c("PKG_LIBS", "PKG_CXXFLAGS"), unset = NA_character_)
    on.exit(for (key in names(old)) {
        if (is.na(old[[key]])) Sys.unsetenv(key) else
            do.call(Sys.setenv, setNames(list(old[[key]]), key))
    }, add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"),
        PKG_CXXFLAGS = paste(Sys.getenv("PKG_CXXFLAGS"),
            paste0("-I", shQuote(file.path(root, "inst", "include")))))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX14")

    results <- list()
    verify <- function(input, expected = NULL, error = NULL, mode = "gmp",
                       negatives = TRUE, integerOutput = FALSE,
                       integerType = integerOutput, whole = TRUE,
                       numericOnly = FALSE) {
        # An independent serialized copy detects mutation of shared R buffers
        # and attributes; another binding to input would not do so.
        before <- unserialize(serialize(input, NULL))
        answer <- tryCatch(list(value = if (mode == "gmp")
            native$conversion_gmp(input, negatives) else
            native$conversion_standard(input, integerOutput, integerType,
                whole, negatives, numericOnly)),
            error = function(e) list(error = conditionMessage(e)))
        stopifnot(identical(input, before))
        wanted <- if (is.null(error)) list(value = expected) else list(error = error)
        if (!identical(answer, wanted)) {
            print(list(input = input, mode = mode, negatives = negatives,
                integerOutput = integerOutput, integerType = integerType,
                whole = whole, numericOnly = numericOnly,
                actual = answer, expected = wanted))
            stop("Conversion result differs from the explicit expectation")
        }
        results[[length(results) + 1L]] <<- answer
    }
    na <- "Each element in input cannot be NA or NaN"
    positive <- "Each element in input must be a positive number"
    wholeError <- "Each element in input must be a whole number"
    precision <- paste0("Number is too large for double precision. Consider ",
                        "using gmp::as.bigz or as.character for input")
    standardPrecision <- "The abs value of each element in input must be less than 2^53"
    integerRange <- "The abs value of each element in input must be less than 2147483647"
    numericError <- "input must be of type numeric or integer"
    signed <- c(-6, 1, 10, 12)
    attributed <- list(setNames(signed, letters[1:4]),
        matrix(signed, 2, dimnames = list(c("a", "b"), c("c", "d"))))
    inputs <- c(list(signed, as.integer(signed), as.character(signed),
        gmp::as.bigz(signed), unclass(gmp::as.bigz(signed))), attributed)
    for (input in inputs) {
        verify(input, c("-6", "1", "10", "12"))
        for (integerOutput in c(FALSE, TRUE)) verify(input,
            if (integerOutput) as.integer(signed) else signed,
            mode = "standard", integerOutput = integerOutput)
    }
    for (input in list(numeric(), integer(), logical(), character(),
                       gmp::as.bigz(integer()))) {
        verify(input, character())
        verify(input, numeric(), mode = "standard")
        verify(input, integer(), mode = "standard", integerOutput = TRUE)
    }
    # Colon sequences use ALTREP on supported R builds. Do not inspect or
    # modify them before passing them through the native conversion path.
    verify(1:10000, as.character(1:10000))
    verify(as.double(1:10000), as.character(1:10000))
    verify(1:10000, as.double(1:10000), mode = "standard")
    verify(as.double(1:10000), 1:10000, mode = "standard", integerOutput = TRUE)
    for (negatives in c(FALSE, TRUE)) {
        verify(c(TRUE, TRUE), c("1", "1"), negatives = negatives)
        for (integerOutput in c(FALSE, TRUE)) verify(c(TRUE, TRUE),
            if (integerOutput) c(1L, 1L) else c(1, 1), mode = "standard",
            integerOutput = integerOutput, negatives = negatives)
        for (input in list(c(FALSE, TRUE), c(0L, 1L), c(0, 1))) {
            verify(input, if (negatives) c("0", "1") else NULL,
                if (negatives) NULL else positive, negatives = negatives)
            verify(input, if (negatives) c(0, 1) else NULL,
                if (negatives) NULL else positive, mode = "standard",
                negatives = negatives)
        }
        for (input in list(c(-1, 1), c(-1L, 1L))) {
            verify(input, if (negatives) c("-1", "1") else NULL,
                if (negatives) NULL else positive, negatives = negatives)
            verify(input, if (negatives) c(-1, 1) else NULL,
                if (negatives) NULL else positive, mode = "standard",
                negatives = negatives)
        }
        for (input in list(c(NA_real_, 6), c(6, NA_real_), c(NaN, 6),
            c(6, NaN), c(NA_integer_, 6L), c(6L, NA_integer_),
            c(NA, TRUE), c(TRUE, NA), c(NA_character_, "6"),
            c("6", NA_character_), gmp::as.bigz(c(NA, 6)))) {
            verify(input, error = na, negatives = negatives)
        }
        # Integer/logical NA promoted to double remains the finite sentinel
        # for a Numeric destination. This deliberately preserves old behavior.
        for (input in list(c(NA_integer_, 6L), c(NA, TRUE))) {
            verify(input, error = "input cannot be NA or NaN", mode = "standard",
                integerType = TRUE, negatives = negatives)
            verify(input, if (negatives) c(-2147483648, as.double(input[2])) else NULL,
                if (negatives) NULL else positive, mode = "standard",
                negatives = negatives)
        }
        for (input in list(c(NA_real_, 6), c(6, NaN))) {
            verify(input, error = "input cannot be NA or NaN", mode = "standard",
                negatives = negatives)
        }
    }
    verify(c(-2147483648, 1), c("-2147483648", "1"))
    verify(c(-2147483648, 1), c(-2147483648, 1), mode = "standard")
    verify(c(-2147483648, 1), error = "input cannot be NA or NaN",
        mode = "standard", integerType = TRUE)
    verify(c(-2147483647L, 2147483647L), c(-2147483647L, 2147483647L),
        mode = "standard", integerOutput = TRUE)
    verify(c(2147483648, 1), error = integerRange,
        mode = "standard", integerOutput = TRUE)
    verify(c(-2147483649, 1), error = integerRange,
        mode = "standard", integerOutput = TRUE)
    boundary <- c(-9007199254740991, 9007199254740991)
    verify(boundary, c("-9007199254740991", "9007199254740991"))
    verify(boundary, boundary, mode = "standard")
    for (input in list(c(2^53, 1), c(-2^53, 1), c(Inf, 1), c(-Inf, 1))) {
        verify(input, error = precision)
        verify(input, error = integerRange, mode = "standard", integerOutput = TRUE)
    }
    verify(c(1, 2^53), error = standardPrecision, mode = "standard")
    verify(c(-2^53, 1), error = positive, negatives = FALSE)
    verify(c(-Inf, 1), error = positive, negatives = FALSE)
    verify(c(-Inf, 1), error = positive, mode = "standard", negatives = FALSE)
    for (input in list(c(1.5, 6), c(6, -1.5))) {
        verify(input, error = wholeError)
        verify(input, error = wholeError, mode = "standard")
        verify(input, input, mode = "standard", whole = FALSE)
        verify(input, as.integer(input), mode = "standard", whole = FALSE,
            integerOutput = TRUE)
    }
    # Positivity, range and missing-value checks must precede whole-number
    # conversion; early/later values also check iteration and assignment order.
    verify(c(-0.5, NA_real_), error = positive, negatives = FALSE)
    verify(c(NA_real_, -0.5), error = na, negatives = FALSE)
    verify(c(1.5, NA_real_), error = wholeError)
    verify(c(2^53, NA_real_), error = precision)
    verify(c(-0.5, NA_real_), error = positive, mode = "standard", negatives = FALSE)
    verify(c(NA_real_, -0.5), error = "input cannot be NA or NaN", mode = "standard")
    verify(c(1.5, NA_real_), error = wholeError, mode = "standard")
    verify(c(2^53, NA_real_), error = standardPrecision, mode = "standard")
    for (input in list(c("6", "12"), gmp::as.bigz(c(6, 12)))) {
        verify(input, error = numericError, mode = "standard", numericOnly = TRUE)
    }
    verify(c("0", "1"), error = "Each element in input must be a positive whole number",
        negatives = FALSE)
    verify(c("-1", "1"), error = "Each element in input must be a positive whole number",
        negatives = FALSE)
    verify(gmp::as.bigz(c(-1, 1)), error = positive, negatives = FALSE)
    verify(as.raw(0:2), error = "input has an invalid bigz header")
    # Unsupported types and scalar lengths exercise unchanged dispatch/suffixes.
    for (input in list(list(1, 2), c(1 + 2i, 3 + 4i), NULL)) {
        verify(input, error = "This type is not supported! No conversion possible for input")
        verify(input, error = "This type is not supported! No conversion possible for input", mode = "standard")
    }
    verify(NA_real_, error = "input cannot be NA or NaN")
    verify(0, error = "input must be a positive number", negatives = FALSE)
    verify(1.5, error = "input must be a whole number")
    if (!is.null(output)) saveRDS(results, output)
    cat(sprintf("Passed %d conversion cases with exact values/errors and unchanged inputs.\n",
                length(results)))
}
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 2L)
main(if (length(args)) args[[1L]] else ".",
     if (length(args) == 2L) args[[2L]] else NULL)
