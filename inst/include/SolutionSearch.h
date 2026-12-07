#ifndef SOLUTION_SEARCH_H
#define SOLUTION_SEARCH_H

#include "ReduceMatrix.h"

// Read-only view of one complete vector, or all smooth values followed by all
// partial values. The split is smoothValues.size(); shorter smooth prefixes
// are not supported. Valid indices are [0, size()). The owners must remain
// alive and unchanged until solution search returns and all workers have joined.
class RelationIntervals {
    const std::vector<mpz_class> &smooth;
    const std::vector<mpz_class> *partial;

public:
    RelationIntervals(const std::vector<mpz_class> &values) :
        smooth(values), partial(nullptr) {}

    RelationIntervals(const std::vector<mpz_class> &smoothValues,
                      const std::vector<mpz_class> &partialValues) :
        smooth(smoothValues), partial(&partialValues) {}

    std::size_t size() const noexcept {
        return smooth.size() + (partial ? partial->size() : 0);
    }

    const mpz_class &operator[](std::size_t i) const {
        return i < smooth.size() ? smooth[i] : (*partial)[i - smooth.size()];
    }
};

// The first matNRows interval values must correspond to the matrix rows.
// Additional trailing values are unused; fewer than matNRows is invalid.
void SolutionSearchIntervals(const std::vector<std::uint8_t> &mat, std::size_t matNRows,
                    std::size_t matNCols, const mpz_class &myNum,
                    const std::vector<mpz_class> &mpzFacBase,
                    const RelationIntervals &testInterval,
                    std::vector<mpz_class> &factors,
                    std::size_t nThreads, bool bShowStats);

// Retain the original contiguous-interval entry point for C++ callers.
void SolutionSearch(const std::vector<std::uint8_t> &mat, std::size_t matNRows,
                    std::size_t matNCols, const mpz_class &myNum,
                    const std::vector<mpz_class> &mpzFacBase,
                    const std::vector<mpz_class> &testInterval,
                    std::vector<mpz_class> &factors,
                    std::size_t nThreads, bool bShowStats);

#endif
