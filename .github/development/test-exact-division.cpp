// Compiled by test-exact-division.R after the production helpers.
[[cpp11::register]]
cpp11::writable::list run_division_factors(std::string value, int mode) {
    mpz_class n(value);
    std::vector<mpz_class> factors;
    std::vector<std::size_t> lengths;
    if (mode == 0) TrialDivision(n, factors, lengths);
    else if (mode == 1) PollardRho(n, 1, factors, lengths);
    else PollardRhoWithConstraint(n, 1, factors, lengths, 1000, 1);

    cpp11::writable::strings outFactors(factors.size());
    cpp11::writable::integers outLengths(lengths.size());
    for (std::size_t i = 0; i < factors.size(); ++i) {
        outFactors[i] = factors[i].get_str();
        outLengths[i] = lengths[i];
    }
    using namespace cpp11::literals;
    return {"residual"_nm = n.get_str(), "factors"_nm = outFactors,
            "lengths"_nm = outLengths};
}

[[cpp11::register]]
cpp11::writable::list run_division_polynomials(std::string value, int segment) {
    const mpz_class n(value);
    std::vector<int> base = {2};
    mpz_class p(2);
    while (p < 43) {
        mpz_nextprime(p.get_mpz_t(), p.get_mpz_t());
        if (mpz_legendre(n.get_mpz_t(), p.get_mpz_t()) == 1)
            base.push_back(p.get_si());
    }
    if (base.size() < 3) throw std::runtime_error("Insufficient factor base");
    const auto distances = GetSieveDist(base, n);
    const std::size_t direct = 2;
    const auto split = std::lower_bound(base.begin(), base.end(), segment)
        - base.begin();
    if (split < direct) throw std::runtime_error("Invalid sieve split");
    std::vector<logType> logs(base.size(), 1);
    std::vector<MPQS::SieveIndex> starts(base.size());
    vec2dint smoothFactors, pairedFactors;
#ifdef COMBINED_PENDING_PARTIALS
    hash64partial pending;
#else
    hash64vec pendingFactors;
    hash64mpz pendingIntervals;
#endif
    std::vector<mpz_class> smooth, paired, allFactors = {mpz_class(-1)};
    std::vector<std::uint64_t> cofactors;
    for (auto prime : base) allFactors.emplace_back(prime);

    // Power-of-two lower bounds avoid the separate, unchanged root-offset
    // edge case when the lower bound is divisible by an odd sieve prime.
    p = base.back();
    for (int i = 0; i < 12; ++i) {
        do { mpz_nextprime(p.get_mpz_t(), p.get_mpz_t()); }
        while (mpz_legendre(n.get_mpz_t(), p.get_mpz_t()) != 1);
        allFactors.push_back(p);
        MPQS::SinglePoly(distances, base, logs, smoothFactors, pairedFactors,
            starts,
#ifdef COMBINED_PENDING_PARTIALS
            pending,
#else
            pendingFactors, pendingIntervals,
#endif
            smooth, cofactors, paired,
            p, n, -64, 0, 128, allFactors.size() - 1, segment, direct, split);
    }
    if (smooth.size() != smoothFactors.size() ||
        paired.size() != pairedFactors.size() || paired.size() != cofactors.size())
        throw std::runtime_error("Relation storage sizes differ");
#ifndef COMBINED_PENDING_PARTIALS
    if (pendingFactors.size() != pendingIntervals.size())
        throw std::runtime_error("Pending storage sizes differ");
#endif

    int negative = 0, repeated = 0;
    std::vector<std::string> snapshot;
    auto verify = [&](const char* kind, const mpz_class& x,
                      const std::vector<int>& factors, std::uint64_t cofactor,
                      int exponent) {
        mpz_class rhs(1), large(std::to_string(cofactor));
        for (int i = 0; i < exponent; ++i) rhs *= large;
        std::vector<int> counts(base.size() + 1);
        std::ostringstream record;
        record << kind << ':' << x.get_str() << ':' << cofactor << ':';
        for (auto index : factors) {
            if (index < 0 || static_cast<std::size_t>(index) >= allFactors.size())
                throw std::runtime_error("Invalid relation factor index");
            rhs *= allFactors[index];
            if (index <= static_cast<int>(base.size())) ++counts[index];
            record << index << ',';
        }
        const mpz_class delta = x * x - rhs;
        if (!mpz_divisible_p(delta.get_mpz_t(), n.get_mpz_t()))
            throw std::runtime_error("Relation congruence failed");
        negative += counts[0] != 0;
        repeated += std::any_of(counts.begin() + 1, counts.end(),
                                [](int count) { return count > 1; });
        snapshot.push_back(record.str());
    };
    for (std::size_t i = 0; i < smooth.size(); ++i)
        verify("smooth", smooth[i], smoothFactors[i], 1, 0);
    for (std::size_t i = 0; i < paired.size(); ++i)
        verify("paired", paired[i], pairedFactors[i], cofactors[i], 2);
    std::vector<std::uint64_t> keys;
#ifdef COMBINED_PENDING_PARTIALS
    for (const auto& entry : pending) keys.push_back(entry.first);
#else
    for (const auto& entry : pendingFactors) keys.push_back(entry.first);
#endif
    std::sort(keys.begin(), keys.end());
    for (auto key : keys)
#ifdef COMBINED_PENDING_PARTIALS
        verify("pending", pending.at(key).interval,
               pending.at(key).factorIndices, key, 1);
#else
        verify("pending", pendingIntervals.at(key), pendingFactors.at(key), key, 1);
#endif

    cpp11::writable::strings records(snapshot.size());
    for (std::size_t i = 0; i < snapshot.size(); ++i) records[i] = snapshot[i];
    using namespace cpp11::literals;
    return {"records"_nm = records, "smooth"_nm = static_cast<int>(smooth.size()),
            "paired"_nm = static_cast<int>(paired.size()),
            "pending"_nm = static_cast<int>(keys.size()),
            "negative"_nm = negative, "repeated"_nm = repeated};
}

[[cpp11::register]]
cpp11::writable::integers division_counts() {
    return {static_cast<int>(checkedUiCount), static_cast<int>(checkedBigCount)};
}
