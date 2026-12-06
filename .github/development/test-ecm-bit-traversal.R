# Manual development checks; not invoked by R CMD check or CI.
# Rscript --vanilla .github/development/test-ecm-bit-traversal.R [source-root]

main <- function(root) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    source <- readLines(file.path(root, "src", "LenstraECM.cpp"))
    first <- grep("^void ecm_add\\(", source)
    multiply <- grep("^void ecm_multiply\\(", source)
    after <- grep("^void InnerLoop\\(", source)
    stopifnot(length(first) == 1L, length(multiply) == 1L,
              length(after) == 1L, first < multiply, multiply < after)

    # Compile current production functions verbatim. The symbolic version
    # substitutes only point addition/doubling, independently checking which
    # scalar the production traversal computes without copying its bit loop.
    arithmetic <- source[seq.int(first, after - 1L)]
    traversal <- source[seq.int(multiply, after - 1L)]
    symbolic <- '
std::size_t additions = 0, doublings = 0;
void ecm_add(const mpz_class &x1, const mpz_class &x2,
             const mpz_class &y1, const mpz_class &y2,
             const mpz_class &, const mpz_class &, const mpz_class &,
             mpz_class &t1, mpz_class &t2, mpz_class &, mpz_class &) {
    ++additions;
    t1 = x1 + y1;
    t2 = x2 + y2;
}
void ecm_double(const mpz_class &x1, const mpz_class &x2,
                const mpz_class &, const mpz_class &, const mpz_class &,
                mpz_class &t1, mpz_class &t2, mpz_class &, mpz_class &) {
    ++doublings;
    t1 = 2 * x1;
    t2 = 2 * x2;
}
'
    wrapper <- '
[[cpp11::register]]
bool check_ecm_bits(std::string scalar) {
    const mpz_class k(scalar), z1 = 1, z2 = 2, c1 = 0, c2 = 0, n = 1000003;
    if (k < 0) throw std::runtime_error("ECM scalars must be nonnegative");
    mpz_class x1 = z1, x2 = z2, t1, t2, t3, t4, q1, q2;
    symbolic::additions = symbolic::doublings = 0;
    symbolic::ecm_multiply(k, z1, z2, c1, c2, x1, x2, n,
                           t1, t2, t3, t4, q1, q2);
    // Production uses positive k. Preserve the historical zero-input result
    // too: it performs the initial doubling and leaves q at the input point.
    const mpz_class expected = k > 0 ? k : mpz_class(1);
    const std::size_t remaining = mpz_sizeinbase(k.get_mpz_t(), 2) - 1;
    return q1 == expected && q2 == 2 * expected &&
        x1 == expected + 1 && x2 == 2 * (expected + 1) &&
        symbolic::additions == remaining && symbolic::doublings == remaining + 1;
}

[[cpp11::register]]
cpp11::writable::strings ecm_coordinates(std::string scalar, std::string modulus) {
    const mpz_class k(scalar), n(modulus);
    // The production curve parameterization for seed s = 17.
    const mpz_class u = 284, v = 68;
    mpz_class x = u * u * u, z = v * v * v, t = v - u;
    mpz_powm_ui(t.get_mpz_t(), t.get_mpz_t(), 3, n.get_mpz_t());
    const mpz_class c1 = (t * (3 * u + v)) % n, c2 = (4 * x * v) % n;
    const mpz_class z1 = x, z2 = z;
    mpz_class t1, t2, t3, t4, q1, q2;
    arithmetic::ecm_multiply(k, z1, z2, c1, c2, x, z, n,
                             t1, t2, t3, t4, q1, q2);
    return {x.get_str(), z.get_str(), q1.get_str(), q2.get_str()};
}

[[cpp11::register]]
cpp11::writable::strings ecm_add_coordinates(cpp11::strings values) {
    if (values.size() == 0 || values.size() % 7 != 0)
        throw std::runtime_error("Expected groups of seven ECM inputs");
    cpp11::writable::strings result(2 * (values.size() / 7));
    // Retain the same scratch objects as operand sizes grow and shrink.
    mpz_class t1 = 17, t2 = -23, t3 = 41, t4 = -59;
    for (R_xlen_t i = 0; i < values.size(); i += 7) {
        const mpz_class x1{std::string(values[i])}, x2{std::string(values[i + 1])};
        const mpz_class y1{std::string(values[i + 2])}, y2{std::string(values[i + 3])};
        const mpz_class z1{std::string(values[i + 4])}, z2{std::string(values[i + 5])};
        const mpz_class n{std::string(values[i + 6])};
        arithmetic::ecm_add(x1, x2, y1, y2, z1, z2, n, t1, t2, t3, t4);
        result[2 * (i / 7)] = t1.get_str();
        result[2 * (i / 7) + 1] = t2.get_str();
    }
    return result;
}
'
    code <- paste(c(
        '#include <cpp11.hpp>', '#include <gmpxx.h>', '#include <stdexcept>',
        'namespace arithmetic {', arithmetic, '}',
        'namespace symbolic {', symbolic, traversal, '}', wrapper
    ), collapse = "\n")
    oldLibs <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(oldLibs)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = oldLibs), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX14")

    two <- gmp::as.bigz(2)
    cases <- as.character(0:512)
    for (bit in c(1L, 2L, 3L, 7L, 8L, 15L, 16L, 31L, 32L, 33L,
                  63L, 64L, 65L, 127L, 128L, 129L, 255L, 256L, 257L)) {
        boundary <- two^bit
        cases <- c(cases, as.character(boundary + (-1:1)),
                   as.character(boundary + two^(bit %/% 2L) + 1L))
    }
    # Long sparse, dense, and alternating patterns exercise sizes reached in
    # later ECM stages, without a timing assertion or a full factorization.
    dense <- two^65000L - 1L
    cases <- unique(c(cases, as.character(two^64999L + two^32768L + 1L),
                      as.character(dense), as.character(dense %/% 3L)))
    for (scalar in cases) stopifnot(native$check_ecm_bits(scalar))

    # Exact projective outputs captured from the pre-change production helper
    # at 6ff4e51; both adjacent ladder points must remain identical.
    fixtures <- read.table(text = '
1000003 1 997280 206483 22906304 314432
1000003 2 938523 923418 997280 206483
1000003 3 740001 371953 938523 923418
1000003 4294967297 951532 402919 542491 806749
1000003 18446744073709551617 169848 797596 747102 743960
1000003 340282366920938463481821351505477763073 147971 288710 123029 59474
1000036000099 1 436983308223 939719025631 22906304 314432
1000036000099 2 83746189758 165136418823 436983308223 939719025631
1000036000099 3 488780206335 639014288989 83746189758 165136418823
1000036000099 4294967297 324623925398 963752294166 510117072836 242551534399
1000036000099 18446744073709551617 689125237217 532937396401 134513150638 58148918404
1000036000099 340282366920938463481821351505477763073 118026502049 33394388892 901637827934 743046288606
', colClasses = "character")
    for (i in seq_len(nrow(fixtures))) {
        expected <- unname(unlist(fixtures[i, 3:6]))
        stopifnot(identical(native$ecm_coordinates(fixtures[i, 2], fixtures[i, 1]),
                            expected))
    }

    # Check addition independently of scalar traversal. Include zero/negative
    # differences and large coordinates to exercise scratch reuse and signs.
    addition <- list(c(7, 3, 11, 5, 13, 17, 1000003),
                     c(-7, 3, 11, -5, -13, 17, 1000003),
                     c(7, -3, -11, 5, 13, -17, 1000003),
                     c(7, 7, 11, 11, 13, 17, 1000003),
                     c(7, -7, 11, -11, 13, 17, 1000003),
                     c(7, 3, 11, 5, 0, 0, 1000003))
    addition <- lapply(addition, as.character)
    for (bits in c(334L, 665L, 1000L)) {
        big <- two^bits
        addition <- c(addition, list(as.character(c(
            big - 17L, big %/% 3L, -big + 29L, big %/% 5L,
            big %/% 7L, -big %/% 11L, big + 267L
        ))))
    }
    expected <- lapply(addition, function(values) {
        z <- gmp::as.bigz(values)
        a <- (z[1L] - z[2L]) * (z[3L] + z[4L])
        b <- (z[1L] + z[2L]) * (z[3L] - z[4L])
        as.character(c((z[6L] * (a + b)^2L) %% z[7L],
                       (z[5L] * (a - b)^2L) %% z[7L]))
    })
    for (i in seq_along(addition)) {
        stopifnot(identical(native$ecm_add_coordinates(addition[[i]]), expected[[i]]))
    }
    # Alternate small and large operands, signs, and zeros without resetting
    # any scratch object; check every output in the sequence independently.
    sequence <- c(1L, 9L, 2L, 8L, 4L, 7L, 6L, 9L, 1L)
    stopifnot(identical(native$ecm_add_coordinates(
        unlist(addition[sequence], use.names = FALSE)),
        unlist(expected[sequence], use.names = FALSE)))
    cat(sprintf(paste0("Passed %d ECM traversal cases, %d coordinate fixtures, ",
                       "%d addition cases, and %d additions sharing scratch.\n"),
                length(cases), nrow(fixtures), length(addition), length(sequence)))
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
