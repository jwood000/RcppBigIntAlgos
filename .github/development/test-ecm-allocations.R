# Manual development diagnostic, excluded from R CMD check and CI.
# Run in a fresh serial R process:
# Rscript --vanilla .github/development/test-ecm-allocations.R [source-root]

main <- function(root) {
    stopifnot(!interactive())
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    source <- readLines(file.path(root, "src", "LenstraECM.cpp"))
    first <- grep("^void ecm_add\\(", source)
    after <- grep("^void InnerLoop\\(", source)
    stopifnot(length(first) == 1L, length(after) == 1L, first < after)
    arithmetic <- source[seq.int(first, after - 1L)]
    # Reuse the existing serial GMP callback wrappers. They delegate to the
    # previous allocator, which remains compatible with already-live objects.
    counter <- readLines(file.path(root, ".github", "development",
                                   "test-divisor-allocations.cpp"))
    wrapper <- '
[[cpp11::register]]
void ecm_allocator_control() {
    mpz_class probe = 1;
    mpz_mul_2exp(probe.get_mpz_t(), probe.get_mpz_t(), 4096);
}

[[cpp11::register]]
cpp11::writable::list measure_ecm_allocations(std::string modulus,
                                             int repetitions) {
    if (repetitions < 1) throw std::runtime_error("Expected positive repetitions");
    const mpz_class n(modulus), u = 284, v = 68;
    const mpz_class z1 = u * u * u, z2 = v * v * v;
    mpz_class k = 1, t = v - u;
    mpz_mul_2exp(k.get_mpz_t(), k.get_mpz_t(), 4096);
    k -= 129;
    mpz_powm_ui(t.get_mpz_t(), t.get_mpz_t(), 3, n.get_mpz_t());
    const mpz_class c1 = (t * (3 * u + v)) % n, c2 = (4 * z1 * v) % n;
    mpz_class x = z1, z = z2, t1, t2, t3, t4, q1, q2;
    // Warm all persistent scratch buffers using the exact work to be measured.
    arithmetic::ecm_multiply(k, z1, z2, c1, c2, x, z, n,
                             t1, t2, t3, t4, q1, q2);
    const mpz_class expectedX = x, expectedZ = z, expectedQ1 = q1, expectedQ2 = q2;
    start_gmp_measurement();
    for (int i = 0; i < repetitions; ++i) {
        x = z1;
        z = z2;
        arithmetic::ecm_multiply(k, z1, z2, c1, c2, x, z, n,
                                 t1, t2, t3, t4, q1, q2);
    }
    auto stats = stop_gmp_measurement();
    if (x != expectedX || z != expectedZ || q1 != expectedQ1 || q2 != expectedQ2) {
        throw std::runtime_error("Repeated ECM coordinates changed");
    }
    return stats;
}
'
    code <- paste(c('#include <gmpxx.h>', '#include <stdexcept>', counter,
                    'namespace arithmetic {', arithmetic, '}', wrapper),
                  collapse = "\n")
    oldLibs <- Sys.getenv("PKG_LIBS", unset = NA_character_)
    on.exit(if (is.na(oldLibs)) Sys.unsetenv("PKG_LIBS") else
        Sys.setenv(PKG_LIBS = oldLibs), add = TRUE)
    Sys.setenv(PKG_LIBS = paste(Sys.getenv("PKG_LIBS"), "-lgmp"))
    native <- new.env(parent = globalenv())
    cpp11::cpp_source(code = code, env = native, cxx_std = "CXX14")
    moduli <- as.character(gmp::as.bigz(2L)^c(334L, 665L, 1000L) + 267L)
    native$install_gmp_counter()
    on.exit(native$restore_gmp_allocator(), add = TRUE)
    native$start_gmp_measurement()
    native$ecm_allocator_control()
    control <- native$stop_gmp_measurement()
    stopifnot(control$allocations > 0, control$blocks == 0,
              control$bytes == 0, control$size_mismatches == 0)
    for (i in seq_along(moduli)) {
        stats <- native$measure_ecm_allocations(moduli[[i]], 3L)
        stopifnot(stats$size_mismatches == 0)
        cat(sprintf(paste0("modulus_bits=%4d scalar_bits=4096 calls=3 ",
                           "allocations=%6.0f reallocations=%4.0f frees=%6.0f\n"),
                    c(335L, 666L, 1001L)[i], stats$allocations,
                    stats$reallocations, stats$frees))
    }
    cat("Allocation counts are observations, not portable thresholds or timings.\n")
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
main(if (length(args)) args[[1L]] else ".")
