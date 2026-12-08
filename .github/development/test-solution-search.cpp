// Compiled only by test-solution-search.R around the current production code.
#include <algorithm>
#include <limits>
#include <stdexcept>
thread_local std::size_t exactCalls = 0, modularCalls = 0;
thread_local mpz_class lastPower;
void observed_pow_ui(mpz_ptr out, mpz_srcptr base, unsigned long exponent) {
    ++exactCalls;
    mpz_pow_ui(out, base, exponent);
    mpz_set(lastPower.get_mpz_t(), out);
}
void observed_powm_ui(mpz_ptr out, mpz_srcptr base, unsigned long exponent, mpz_srcptr n) {
    ++modularCalls;
    mpz_powm_ui(out, base, exponent, n);
    mpz_set(lastPower.get_mpz_t(), out);
}
// Production definitions are inserted here.
static_assert(std::numeric_limits<BasisMask>::digits == 64, "Expected 64-bit masks");

[[cpp11::register]]
cpp11::writable::list basis_case(cpp11::integers input, int rows, int cols) {
    const std::size_t stride = (cols + wordSize - 1) / wordSize;
    std::vector<std::bitset<wordSize>> reduced;
    for (int i = 0; i < rows; ++i) {
        std::vector<std::bitset<wordSize>> row(stride);
        bool nonzero = false;
        for (int j = 0; j < cols; ++j) if (input[i * cols + j]) {
            row[j / wordSize].set(j % wordSize); nonzero = true;
        }
        if (nonzero) reduced.insert(reduced.end(), row.begin(), row.end());
    }
    std::vector<std::size_t> permutation(cols);
    std::iota(permutation.begin(), permutation.end(), 0);
    ReduceMatrix(reduced, permutation, cols, reduced.size() / stride);
    const std::size_t rank = reduced.size() / stride;
    std::vector<std::size_t> free(permutation.begin() + rank, permutation.end());
    std::sort(free.begin(), free.end());
    const auto count = free.size(), words = (count + 63) / 64;
    std::vector<BasisMask> packed(cols * words);
    InitializeFreeMat(free, packed, words);
    ProcessFreeMat(reduced, permutation, packed, rank, cols, words);
    cpp11::writable::integers basis(count * cols), outFree(free.size()), outCols(cols);
    for (std::size_t i = 0; i < count; ++i) {
        for (int j = 0; j < cols; ++j)
            basis[i * cols + j] = (packed[j * words + i / 64] >> (i % 64)) & 1;
    }
    for (std::size_t i = 0; i < free.size(); ++i) outFree[i] = free[i];
    for (int j = 0; j < cols; ++j) outCols[j] = permutation[j];
    using namespace cpp11::literals;
    return {"rank"_nm = int(rank), "basis"_nm = basis,
            "free"_nm = outFree, "permutation"_nm = outCols};
}

[[cpp11::register]]
bool high_mask_case() {
    const BasisMask high = BasisMask{1} << 63;
    const mpz_class n(77);
    const std::vector<mpz_class> bases = {23};
    for (bool cancel : {false, true}) {
        const std::vector<BasisMask> masks = cancel ?
            std::vector<BasisMask>{high | 1, high, 1} : std::vector<BasisMask>{high, high};
        const std::vector<std::uint8_t> mat = cancel ?
            std::vector<std::uint8_t>{0, 0, 0, 1, 0, 1} : std::vector<std::uint8_t>{0, 1, 0, 1};
        const std::vector<mpz_class> values = cancel ?
            std::vector<mpz_class>{34, 10, 32} : std::vector<mpz_class>{10, 32};
        std::vector<mpz_class> factors = {101, 103, 107, 109};
        std::vector<char> result = {1, 0};
        const BasisMask selection = cancel ? high | 1 : high;
        GetSolution(masks, mat, bases, values, factors, n, masks.size(), 2,
                    &selection, 1, 1, result);
        if (factors != std::vector<mpz_class>({101, 103, 7, 11}) ||
            result != std::vector<char>({1, 1})) return false;
    }
    return true;
}

[[cpp11::register]]
bool multiword_mask_cases() {
    const BasisMask high = BasisMask{1} << 63;
    const std::vector<mpz_class> bases = {23}, values = {34, 10, 32};
    for (std::size_t words : {2u, 3u}) {
        // Selecting both endpoint bits cancels the first relation. Only the
        // pair in the last word remains; including the first gives a trivial gcd.
        std::vector<BasisMask> masks(3 * words), selection(words);
        masks[0] = masks[words - 1] = high;
        masks[2 * words - 1] = masks[3 * words - 1] = high;
        selection.front() = selection.back() = high;
        std::vector<mpz_class> factors = {101, 103, 107, 109};
        std::vector<char> result = {1, 0};
        GetSolution(masks, {0, 0, 0, 1, 0, 1}, bases, values,
                    factors, mpz_class(77), 3, 2, selection.data(), words, 1, result);
        if (factors != std::vector<mpz_class>({101, 103, 7, 11}) ||
            result != std::vector<char>({1, 1})) return false;
    }
    return true;
}

[[cpp11::register]]
bool proper_factor_cases() {
    // Both gcd branches can share a factor when X and N are not coprime.
    for (int x : {7, 70, 0}) {
        const mpz_class n(77), base(x ? 7 : 77);
        const std::vector<mpz_class> bases = {base}, values = {x};
        std::vector<mpz_class> factors = {101, 103, 107, 109};
        std::vector<char> result = {1, 1};
        const BasisMask selection = 1;
        if ((mpz_class(x) * x - base * base) % n != 0) return false;
        GetSolution({1}, {0, 2}, bases, values, factors, n, 1, 2, &selection, 1, 1, result);
        const std::vector<mpz_class> expected = x ?
            std::vector<mpz_class>{101, 103, 7, 11} :
            std::vector<mpz_class>{101, 103, 107, 109};
        if (factors != expected || result != std::vector<char>({1, char(x != 0)}))
            return false;
    }
    return true;
}

[[cpp11::register]]
cpp11::writable::strings search_case(cpp11::integers exponents, int rows, int cols,
                                     cpp11::strings input, int split, int threads, bool view) {
    std::vector<std::uint8_t> mat(exponents.begin(), exponents.end());
    std::vector<mpz_class> values;
    for (auto value : input) values.emplace_back(std::string(value));
    const std::vector<mpz_class> smooth(values.begin(), values.begin() + split);
    const std::vector<mpz_class> partial(values.begin() + split, values.end()), bases = {23};
    std::vector<mpz_class> factors = {101, 103};
    const mpz_class n(77);
    if (view) SolutionSearchIntervals(mat, rows, cols, n, bases,
        RelationIntervals(smooth, partial), factors, threads, false);
    else {
        const auto search = &SolutionSearch; // Preserve the original unique entry point.
        search(mat, rows, cols, n, bases, values, factors, threads, false);
    }
    return {factors[0].get_str(), factors[1].get_str()};
}

[[cpp11::register]]
bool view_case(cpp11::strings input, int split) {
    std::vector<mpz_class> smooth, partial;
    for (R_xlen_t i = 0; i < input.size(); ++i)
        (i < split ? smooth : partial).emplace_back(std::string(input[i]));
    const RelationIntervals view(smooth, partial), copy(view), a(smooth), b(partial);
    static_assert(noexcept(view.size()), "Interval size must not throw");
    if (view.size() != std::size_t(input.size()) || copy.size() != view.size() ||
        a.size() != smooth.size() || b.size() != partial.size()) return false;
    for (R_xlen_t i = 0; i < input.size(); ++i) {
        const auto &owner = i < split ? smooth[i] : partial[i - split];
        const auto &single = i < split ? a[i] : b[i - split];
        if (view[i].get_str() != std::string(input[i]) || &view[i] != &owner ||
            &copy[i] != &owner || &single != &owner ||
            view[i].get_mpz_t()->_mp_d != owner.get_mpz_t()->_mp_d) return false;
    }
    return true;
}

// Independent exact multiplication oracle; not GMP's pow/powm functions.
mpz_class exact_power(mpz_class base, unsigned long exponent) {
    mpz_class result = 1;
    while (exponent) {
        if (exponent & 1u) result *= base;
        exponent >>= 1;
        if (exponent) base *= base;
    }
    return result;
}

[[cpp11::register]]
bool power_case(std::string value, int exponent, std::string primeP,
                std::string primeQ, bool expectModular) {
    const mpz_class base(value), p(primeP), q(primeQ), n = p * q;
    mpz_class inverse, unity;
    if (!mpz_invert(inverse.get_mpz_t(), p.get_mpz_t(), q.get_mpz_t()))
        cpp11::stop("Fixture factors must be coprime");
    unity = 1 - 2 * p * inverse; // 1 modulo p, -1 modulo q.
    const std::size_t rows = (std::size_t(exponent) + 126) / 127;
    std::vector<BasisMask> masks(rows, 1);
    std::vector<std::uint8_t> mat(rows * 2);
    std::vector<mpz_class> values(rows), factors = {101, 103, 107, 109};
    const std::vector<mpz_class> bases = {base};
    std::vector<char> result = {1, 0};
    int remaining = exponent;
    for (std::size_t i = 0; i < rows; ++i) {
        const int count = std::min(remaining, 127);
        remaining -= count;
        mat[i * 2 + 1] = 2 * count;
        values[i] = exact_power(base, count) % n;
    }
    values[0] = (values[0] * unity) % n;
    exactCalls = modularCalls = 0;
    const BasisMask selection = 1;
    GetSolution(masks, mat, bases, values, factors, n, rows, 2, &selection, 1, 1, result);
    const mpz_class expected = exact_power(base, exponent) % n;
    if (lastPower % n != expected || exactCalls != (expectModular ? 0u : 1u) ||
        modularCalls != (expectModular ? 1u : 0u)) return false;
    return factors == std::vector<mpz_class>({101, 103, p, q}) &&
           result == std::vector<char>({1, 1});
}
