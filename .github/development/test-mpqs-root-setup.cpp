// Compiled only by test-mpqs-root-setup.R after the extracted production code.
struct RootInputs {
    int first, q, lowRoot, highRoot;
};

// Construct one polynomial satisfying A*C = B^2 - root^2 modulo every prime.
// The signed seed varies its integer size without breaking those identities.
mpz_class coherent_first(const mpz_class& a, const mpz_class& b,
                         const mpz_class& seed, const std::vector<int>& primes,
                         const std::vector<std::size_t>& roots, int low) {
    mpz_class c = 0, modulus = 1;
    for (std::size_t i = 0; i < primes.size(); ++i) {
        const mpz_class p(primes[i]), root(static_cast<unsigned long>(roots[i]));
        mpz_class inverse, residue, correction;
        if (!mpz_invert(inverse.get_mpz_t(), a.get_mpz_t(), p.get_mpz_t()))
            throw std::runtime_error("Fixture A must be invertible");
        residue = (b * b - root * root) * inverse;
        if (!mpz_invert(inverse.get_mpz_t(), modulus.get_mpz_t(), p.get_mpz_t()))
            throw std::runtime_error("Fixture primes must be distinct");
        correction = (residue - c) * inverse;
        mpz_mod(correction.get_mpz_t(), correction.get_mpz_t(), p.get_mpz_t());
        c += modulus * correction;
        modulus *= p;
    }
    c += seed * modulus;
    return (a * low + 2 * b) * low + c;
}

RootInputs expected_roots(const mpz_class& a, const mpz_class& b,
                         const mpz_class& first, int p, int root, int low) {
    if (a <= 0 || p <= 1 || root < 0 || root >= p || low > 0)
        throw std::runtime_error("Invalid root-setup fixture");
    const mpz_class prime(p);
    mpz_class inverse, left, right, remainder;
    if (!mpz_invert(inverse.get_mpz_t(), a.get_mpz_t(), prime.get_mpz_t()))
        throw std::runtime_error("Fixture A must be invertible");
    // Independent GMP arithmetic: no fixed-width products or signed inverse.
    left = (mpz_class(root) - b) * inverse;
    right = (-mpz_class(root) - b) * inverse;
    mpz_mod(left.get_mpz_t(), left.get_mpz_t(), prime.get_mpz_t());
    mpz_mod(right.get_mpz_t(), right.get_mpz_t(), prime.get_mpz_t());
    mpz_mod(remainder.get_mpz_t(), first.get_mpz_t(), prime.get_mpz_t());
    if (left > right) std::swap(left, right);
    return {static_cast<int>(remainder.get_si()), (low % p) + p,
            static_cast<int>(left.get_si()), static_cast<int>(right.get_si())};
}

[[cpp11::register]]
int check_root_arithmetic(std::string aa, std::string bb, std::string ff,
                          int p, int root, int low, int segment) {
    const mpz_class a(aa), b(bb);
    const int inverse = int_invert(mpz_fdiv_ui(a.get_mpz_t(), p), p);
    const mpz_class identity = a * inverse - 1;
    if (!mpz_divisible_ui_p(identity.get_mpz_t(), p) || inverse == 0)
        throw std::runtime_error("Integer inverse disagrees with GMP");
    std::vector<int> primes = {p};
    std::vector<logType> weights = {7}, logs(segment);
    std::vector<std::size_t> roots = {static_cast<std::size_t>(root)};
    const mpz_class first = coherent_first(a, b, mpz_class(ff), primes, roots, low);
    const auto expected = expected_roots(a, b, first, p, root, low);
    std::vector<capture::SieveIndex> states(1);
    capture::SieveListsInit(primes, weights, roots, logs, states,
                            a, b, 0, low, segment);
    const auto& got = states[0];
    // InitialSet only branches on zero: nonzero magnitudes are immaterial.
    if ((got.first == 0) != (expected.first == 0) || got.q != expected.q ||
        got.lowRoot != expected.lowRoot || got.highRoot != expected.highRoot ||
        got.prime != p || got.segment != segment ||
        got.small != (p < segment) || got.large != (p >= segment))
        throw std::runtime_error("Root arithmetic differs from GMP oracle");
    return inverse > 0 ? 1 : -1;
}

[[cpp11::register]]
int check_root_states(std::string aa, std::string bb, std::string ff,
                      cpp11::integers inputPrimes, cpp11::integers inputRoots,
                      int start, int low, int segment, bool oldBoundary) {
    if (inputPrimes.size() != inputRoots.size() || start < 0 ||
        start > inputPrimes.size() || segment < 1 || segment > 1024)
        throw std::runtime_error("Invalid state fixture dimensions");
    const mpz_class a(aa), b(bb);
    std::vector<int> primes(inputPrimes.begin(), inputPrimes.end());
    std::vector<std::size_t> roots;
    for (auto r : inputRoots) roots.push_back(r);
    const mpz_class first = oldBoundary ? mpz_class(ff) :
        coherent_first(a, b, mpz_class(ff), primes, roots, low);
    std::vector<logType> weights(primes.size(), 7);
    std::vector<logType> actualLogs(segment), expectedLogs(segment);
    std::vector<actual::SieveIndex> actualStates(primes.size()), expectedStates(primes.size());
    for (std::size_t i = 0; i < primes.size(); ++i) {
        // Limit the downstream signed-int offset arithmetic to ordinary primes.
        if (primes[i] < 2 || primes[i] > 1000003)
            throw std::runtime_error("State fixture prime is outside the safe range");
        actualStates[i].ind_1 = expectedStates[i].ind_1 = -17;
        actualStates[i].ind_2 = expectedStates[i].ind_2 = -23;
        actualStates[i].offset = expectedStates[i].offset = -31;
        if (i < static_cast<std::size_t>(start)) continue;
        const auto want = expected_roots(a, b, first, primes[i], roots[i], low);
        expectedStates[i].InitialSet(want.first, want.q, want.lowRoot,
                                     want.highRoot, primes[i], segment);
        if (primes[i] < segment)
            expectedStates[i].SmallSieve(expectedLogs, segment, primes[i], weights[i]);
        else
            expectedStates[i].LargeSieve(expectedLogs, segment, primes[i], weights[i]);
    }
    actual::SieveListsInit(primes, weights, roots, actualLogs, actualStates,
                           a, b, start, low, segment);
    if (oldBoundary) {
        // Compatibility check for the known InitialSet edge, not a statement
        // that these offsets are mathematically correct. Preserve it here.
        std::vector<logType> historical(26);
        for (int i : {0, 12, 13, 25}) historical[i] = 7;
        if (actualLogs != historical)
            throw std::runtime_error("Existing zero-residue boundary changed");
    }
    for (int step = 0; step < 4; ++step) {
        if (actualLogs != expectedLogs)
            throw std::runtime_error("Sieve logs differ from GMP-derived roots");
        for (std::size_t i = 0; i < primes.size(); ++i) {
            const auto& x = actualStates[i]; const auto& y = expectedStates[i];
            if (x.ind_1 != y.ind_1 || x.ind_2 != y.ind_2 || x.offset != y.offset)
                throw std::runtime_error("Sieve state differs from GMP-derived roots");
        }
        std::fill(actualLogs.begin(), actualLogs.end(), 0);
        std::fill(expectedLogs.begin(), expectedLogs.end(), 0);
        for (std::size_t i = start; i < primes.size(); ++i) {
            if (primes[i] < segment) {
                actualStates[i].SmallSieve(actualLogs, segment, primes[i], weights[i]);
                expectedStates[i].SmallSieve(expectedLogs, segment, primes[i], weights[i]);
            } else {
                actualStates[i].LargeSieve(actualLogs, segment, primes[i], weights[i]);
                expectedStates[i].LargeSieve(expectedLogs, segment, primes[i], weights[i]);
            }
        }
    }
    return 4 * (primes.size() - start);
}
