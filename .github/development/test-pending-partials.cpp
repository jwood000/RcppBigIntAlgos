// Compiled only by test-pending-partials.R after the actual production helpers.
struct TestPartial {
    std::vector<int> factors;
    mpz_class interval;
};
using TestPending = std::map<std::uint64_t, TestPartial>;
int transferredNodeChecks = 0;

[[cpp11::register]]
int transferred_node_checks() { return transferredNodeChecks; }

void require_relation(bool okay, const char* message) {
    if (!okay) throw std::runtime_error(message);
}

TestPending read_pending(const Polynomial& poly) {
    TestPending out;
#ifdef COMBINED_PENDING_PARTIALS
    for (const auto& item : poly.pendingPartials)
        out.emplace(item.first, TestPartial{item.second.factorIndices,
                                           item.second.interval});
#else
    require_relation(poly.partFactorsMap.size() == poly.partIntvlMap.size(),
                     "Pending maps differ in size");
    for (const auto& item : poly.partFactorsMap)
        out.emplace(item.first, TestPartial{item.second,
                                           poly.partIntvlMap.at(item.first)});
#endif
    return out;
}

void add_pending(Polynomial& poly, std::uint64_t key,
                 const std::vector<int>& factors, const mpz_class& interval) {
#ifdef COMBINED_PENDING_PARTIALS
    poly.pendingPartials.emplace(key, PendingPartial{factors, interval});
#else
    poly.partFactorsMap.emplace(key, factors);
    poly.partIntvlMap.emplace(key, interval);
#endif
}

void merge_into(Polynomial& worker, Polynomial& master) {
#ifdef NODE_TRANSFER_PENDING_PARTIALS
    // Unmatched entries must retain their mapped-object addresses: moving
    // payloads into newly allocated map nodes would not satisfy this check.
    std::vector<std::pair<std::uint64_t, const PendingPartial*>> unmatched;
    for (const auto& item : worker.pendingPartials) {
        if (master.pendingPartials.count(item.first) == 0)
            unmatched.emplace_back(item.first, &item.second);
    }
#endif
    worker.MergeMaster(master.powsOfSmooths, master.powsOfPartials,
#ifdef COMBINED_PENDING_PARTIALS
                       master.pendingPartials,
#else
                       master.partFactorsMap, master.partIntvlMap,
#endif
                       master.smoothInterval, master.largeCoFactors,
                       master.partialInterval);
#ifdef COMBINED_PENDING_PARTIALS
    require_relation(worker.pendingPartials.empty(), "Consumed worker not cleared");
#endif
#ifdef NODE_TRANSFER_PENDING_PARTIALS
    for (const auto& item : unmatched) {
        const auto found = master.pendingPartials.find(item.first);
        require_relation(found != master.pendingPartials.end() &&
                         &found->second == item.second,
                         "Unmatched pending node was not transferred intact");
        ++transferredNodeChecks;
    }
#endif
    // FactorParallel refreshes these counters after its ordered merge loop.
    master.nSmooth = master.smoothInterval.size();
    master.nPartial = master.partialInterval.size();
    require_relation(master.nSmooth == master.powsOfSmooths.size() &&
                     master.nPartial == master.powsOfPartials.size() &&
                     master.nPartial == master.largeCoFactors.size(),
                     "Completed relation vectors/counters differ");
}

struct RelationSnapshot {
    std::vector<std::string> records;
    int smooth = 0, paired = 0, pending = 0, negative = 0, repeated = 0;
};

RelationSnapshot snapshot(const Polynomial& poly, const mpz_class& n,
                          const std::vector<mpz_class>& allFactors) {
    RelationSnapshot out;
    require_relation(poly.smoothInterval.size() == poly.powsOfSmooths.size() &&
        poly.partialInterval.size() == poly.powsOfPartials.size() &&
        poly.partialInterval.size() == poly.largeCoFactors.size(),
        "Relation vector sizes differ");
    auto verify = [&](const char* kind, const mpz_class& x,
                      const std::vector<int>& factors, std::uint64_t key,
                      int exponent) {
        mpz_class rhs(1), cofactor(std::to_string(key));
        for (int i = 0; i < exponent; ++i) rhs *= cofactor;
        std::vector<int> counts(allFactors.size());
        std::ostringstream record;
        record << kind << ':' << x.get_str() << ':' << key << ':';
        for (auto index : factors) {
            require_relation(index >= 0 && static_cast<std::size_t>(index) <
                             allFactors.size(), "Invalid factor index");
            rhs *= allFactors[index];
            ++counts[index];
            record << index << ',';
        }
        const mpz_class delta = x * x - rhs;
        require_relation(mpz_divisible_p(delta.get_mpz_t(), n.get_mpz_t()),
                         "Relation congruence failed");
        out.negative += counts[0] != 0;
        out.repeated += std::any_of(counts.begin() + 1, counts.end(),
                                   [](int count) { return count > 1; });
        out.records.push_back(record.str());
    };
    for (std::size_t i = 0; i < poly.smoothInterval.size(); ++i)
        verify("smooth", poly.smoothInterval[i], poly.powsOfSmooths[i], 1, 0);
    for (std::size_t i = 0; i < poly.partialInterval.size(); ++i)
        verify("paired", poly.partialInterval[i], poly.powsOfPartials[i],
               poly.largeCoFactors[i], 2);
    const auto pending = read_pending(poly); // Canonicalize pending keys only.
    for (const auto& item : pending)
        verify("pending", item.second.interval, item.second.factors, item.first, 1);
    out.smooth = poly.smoothInterval.size();
    out.paired = poly.partialInterval.size();
    out.pending = pending.size();
    return out;
}

cpp11::writable::strings records_to_r(const std::vector<std::string>& records) {
    cpp11::writable::strings out(records.size());
    for (std::size_t i = 0; i < records.size(); ++i) out[i] = records[i];
    return out;
}

[[cpp11::register]]
cpp11::writable::strings run_pending_synthetic() {
    const mpz_class n(77);
    const std::vector<mpz_class> factors = {-1, 2, 23, 67, 7, 19, 3, 17};
    Polynomial master(factors.size());
    // Existing smooth and completed pair stay ahead of all worker output.
    master.powsOfSmooths = {{1, 1}};
    master.smoothInterval = {9}; // 9^2 - 77 = 4.
    master.powsOfPartials = {{1, 1, 2, 1, 1}};
    master.partialInterval = {363};
    master.largeCoFactors = {11};
    add_pending(master, 11, {1, 1}, 11);
    std::vector<std::string> all;
    auto save = [&]() {
        const auto state = snapshot(master, n, factors);
        all.push_back("stage");
        all.insert(all.end(), state.records.begin(), state.records.end());
    };
    { Polynomial empty(factors.size()); merge_into(empty, master); }
    save();
    {
        Polynomial disjoint(factors.size());
        add_pending(disjoint, 19, {0, 1, 1}, 1); // 1^2 = -4 * 19 (mod 77).
        merge_into(disjoint, master);
    }
    save();
    {
        Polynomial worker(factors.size());
        worker.powsOfSmooths = {{0, 0, 1, 1}};
        worker.smoothInterval = {-9};
        worker.powsOfPartials = {{2, 1, 1, 1, 3, 1}};
        worker.partialInterval = {1815};
        worker.largeCoFactors = {11};
        add_pending(worker, 11, {2, 1, 1}, 33);
        merge_into(worker, master);
    }
    require_relation(master.powsOfPartials == vec2dint{
        {1, 1, 2, 1, 1}, {2, 1, 1, 1, 3, 1}, {1, 1, 2, 1, 1}},
        "Completed worker records must precede cross-worker matches");
    require_relation(master.partialInterval == std::vector<mpz_class>{363, 1815, 363},
                     "Pair interval product/order differs");
    save();
    {
        Polynomial third(factors.size());
        add_pending(third, 11, {1, 3, 1}, 55);
        merge_into(third, master);
    }
    require_relation(read_pending(master).at(11).factors == std::vector<int>{1, 3, 1},
                     "Third cofactor occurrence did not remain pending");
    save();
    {
        Polynomial fourth(factors.size());
        add_pending(fourth, 11, {5, 1, 4, 1}, 77);
        merge_into(fourth, master);
    }
    require_relation(master.powsOfPartials.back() ==
                     std::vector<int>{1, 3, 1, 5, 1, 4, 1} &&
                     master.partialInterval.back() == 4235 &&
                     read_pending(master).count(11) == 0,
                     "Fourth cofactor occurrence did not pair in factor order");
    save();
    {
        Polynomial worker(factors.size());
        add_pending(worker, 19, {0, 1, 1}, 1);
        add_pending(worker, 11, {1, 1}, 11);
        merge_into(worker, master);
    }
    save();
    { Polynomial empty(factors.size()); merge_into(empty, master); }
    save();
    // Force destination growth after every worker has been destroyed.
    {
        Polynomial worker(factors.size());
        for (int i = 0; i < 128; ++i) {
            worker.powsOfSmooths.push_back({1, 1});
            worker.smoothInterval.emplace_back(9);
        }
        merge_into(worker, master);
    }
    save();
    return records_to_r(all);
}

[[cpp11::register]]
cpp11::writable::list run_pending_collection(std::string value, int segment,
                                            int workers) {
    const mpz_class n(value);
    std::vector<int> base = {2};
    mpz_class p(2);
    while (p < 43) {
        mpz_nextprime(p.get_mpz_t(), p.get_mpz_t());
        if (mpz_legendre(n.get_mpz_t(), p.get_mpz_t()) == 1)
            base.push_back(p.get_si());
    }
    const auto distances = GetSieveDist(base, n);
    const std::size_t direct = 2;
    const auto split = std::lower_bound(base.begin(), base.end(), segment)
        - base.begin();
    require_relation(split >= direct, "Invalid sieve split");
    std::vector<logType> logs(base.size(), 1);
    std::vector<mpz_class> allFactors = {mpz_class(-1)}, mpzBase;
    for (auto prime : base) {
        allFactors.emplace_back(prime);
        mpzBase.emplace_back(prime);
    }
    p = base.back();
    for (int i = 0; i < 27; ++i) {
        do { mpz_nextprime(p.get_mpz_t(), p.get_mpz_t()); }
        while (mpz_legendre(n.get_mpz_t(), p.get_mpz_t()) != 1);
        allFactors.push_back(p);
        mpzBase.push_back(p);
    }
    int prefixes = 0;
    auto collect = [&](Polynomial& poly, int first, int count) {
        poly.SetMpzFacSize(base.size() + first);
        for (int i = 0; i < count; ++i) {
            const auto pending = read_pending(poly);
            const auto completed = poly.partialInterval.size();
            poly.SievePolys(distances, base, logs, mpzBase, n, -64, 0,
                            128, segment, direct, split, 1);
            auto unpaired = pending;
            for (std::size_t j = completed; j < poly.partialInterval.size(); ++j) {
                const auto key = poly.largeCoFactors[j];
                const auto found = unpaired.find(key);
                if (found == unpaired.end()) continue;
                const auto& prefix = found->second.factors;
                const auto& actual = poly.powsOfPartials[j];
                require_relation(actual.size() >= prefix.size() + 2 &&
                    std::equal(prefix.begin(), prefix.end(), actual.begin()) &&
                    actual[prefix.size()] == poly.mpzFacSize &&
                    actual[prefix.size() + 1] == poly.mpzFacSize,
                    "SinglePoly must retain stored factors before current factors");
                ++prefixes;
                unpaired.erase(found);
            }
            snapshot(poly, n, allFactors);
        }
    };
    Polynomial master(base.size());
    collect(master, 0, 3);
    { Polynomial empty(base.size()); merge_into(empty, master); }
    for (int i = 0; i < workers; ++i) {
        // Scope destruction occurs before inspecting the merged destination.
        {
            Polynomial worker(base.size());
            collect(worker, 3 + i * (24 / workers), 24 / workers);
            merge_into(worker, master);
        }
        snapshot(master, n, allFactors);
    }
    { Polynomial empty(base.size()); merge_into(empty, master); }
    const auto answer = snapshot(master, n, allFactors);
    using namespace cpp11::literals;
    return {"records"_nm = records_to_r(answer.records),
            "smooth"_nm = answer.smooth, "paired"_nm = answer.paired,
            "pending"_nm = answer.pending, "stored_prefix"_nm = prefixes,
            "negative"_nm = answer.negative, "repeated"_nm = answer.repeated};
}
