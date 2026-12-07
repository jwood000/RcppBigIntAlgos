# Development-only native checks; excluded from package archives and CI.
# Rscript --vanilla .github/development/test-mpqs-root-setup.R [source-root]

main <- function(root) {
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    extract <- function(file, from, to) {
        x <- readLines(file.path(root, file))
        first <- grep(from, x); after <- grep(to, x)
        stopifnot(length(first) == 1L, length(after) == 1L, first < after)
        x[seq.int(first, after - 1L)]
    }
    inverse <- extract("src/SieveUtils.cpp", "^int int_invert\\(",
                       "^// Getting quadratic residues")
    arithmetic <- extract("src/MultiPoly.cpp", "^    void SieveListsInit\\(",
                          "^    void SinglePoly\\(")
    realMethods <- extract("src/MultiPoly.cpp", "^    bool SieveIndex::IsDivisible\\(",
                           "^    void SinglePoly\\(")
    header <- readLines(file.path(root, "inst", "include", "MultPoly.h"))
    first <- grep("^    class SieveIndex", header)
    after <- grep("^    };", header)
    stopifnot(length(first) == 1L, length(after) == 1L, first < after)
    # Expose only the private fields in the temporary wrapper to compare all
    # index state; the production methods are compiled verbatim.
    declaration <- sub("private:", "public:", header[seq.int(first, after)])
    capture <- '
struct SieveIndex {
    int first = -1, q = -1, lowRoot = -1, highRoot = -1;
    int prime = -1, segment = -1, small = 0, large = 0;
    void InitialSet(int f, int qq, int lo, int hi, int p, int size) {
        first=f; q=qq; lowRoot=lo; highRoot=hi; prime=p; segment=size;
    }
    void SmallSieve(std::vector<logType>&, int, int, logType) { ++small; }
    void LargeSieve(std::vector<logType>&, int, int, logType) { ++large; }
};
'
    script <- commandArgs(FALSE)
    script <- sub("^--file=", "", script[grepl("^--file=", script)])
    stopifnot(length(script) == 1L)
    wrapper <- readLines(file.path(dirname(script), "test-mpqs-root-setup.cpp"))
    code <- paste(c('#include <cpp11.hpp>', '#include <gmpxx.h>',
        '#include <algorithm>', '#include <cstdint>', '#include <stdexcept>',
        '#include <vector>', 'using logType = std::uint16_t;', inverse,
        'namespace actual {', declaration, realMethods, '}',
        'namespace capture {', capture, arithmetic, '}', wrapper), collapse = "\n")
    oldLibs <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(oldLibs)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = oldLibs), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX17")

    # Boundary arithmetic is captured before InitialSet. Its existing offset
    # formulas are not safe near INT_MAX and are intentionally not exercised
    # there by this optimization's tests.
    huge <- gmp::as.bigz(10)^120L + 37L
    primes <- c(2L, 3L, 5L, 7L, 97L, 65537L, 1000003L, 2147483647L)
    stopifnot(all(gmp::isprime(gmp::as.bigz(primes)) > 0L))
    count <- 0L; signs <- integer(0)
    for (p in primes) {
        bigP <- gmp::as.bigz(p)
        residues <- unique(c(1L, min(2L, p - 1L), p %/% 2L, p - 1L))
        roots <- unique(c(0L, 1L, p %/% 2L, p - 1L))
        for (a in residues) for (r in roots) {
            for (b in as.character(c(-huge * bigP - 1L,
                                      gmp::as.bigz(0), huge * bigP + 1L))) {
                # The native oracle constructs C consistent with A, B and the
                # modular roots; f chooses its signed multiple of the modulus.
                for (f in as.character(c(-huge * bigP - 1L,
                                          gmp::as.bigz(0), huge * bigP + 1L))) {
                    lows <- unique(c(0L, -1L, -p,
                        if (p < 2147483647L) -p - 1L))
                    for (low in lows) {
                        signs <- c(signs, native$check_root_arithmetic(
                            as.character(huge * bigP + a), b, f, p, r, low, 64L))
                        count <- count + 1L
                    }
                }
            }
        }
    }
    stopifnot(setequal(signs, c(-1L, 1L)))

    # Real state tests remain in ordinary prime ranges, check skipped prefixes,
    # and exercise both sieve branches over four successive segments.
    primes <- c(3L, 5L, 7L, 13L, 31L, 61L, 127L, 257L, 65537L)
    roots <- c(0L, 1L, 6L, 5L, 30L, 17L, 126L, 0L, 65536L)
    # A is a square and invertible modulo every listed factor-base prime.
    # The native fixture uses CRT to construct C satisfying all modular roots.
    a <- gmp::nextprime(huge)^2L
    stateCount <- calls <- 0L
    for (b in as.character(c(-huge, gmp::as.bigz(0), huge))) {
        for (f in as.character(c(-huge, gmp::as.bigz(0), huge))) {
            for (low in c(-390L, -256L, 0L)) for (size in c(32L, 64L, 128L)) {
                for (start in c(0L, 2L, length(primes))) {
                    stateCount <- stateCount + native$check_root_states(
                        as.character(a), b, f, primes, roots, start, low, size, FALSE)
                    calls <- calls + 1L
                }
            }
        }
    }
    # Historical helper-level edge: N=77, q=71, A=5041, B=-2111,
    # Q(-26)=3518372. Keep the old offsets while optimizing root arithmetic.
    stateCount <- stateCount + native$check_root_states(
        "5041", "-2111", "3518372", 13L, 5L, 0L, -26L, 26L, TRUE)
    calls <- calls + 1L
    cat(sprintf("Passed %d root-arithmetic cases and %d state/sieve cases (%d prime/segment states).\n",
                count, calls, stateCount))
}
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
