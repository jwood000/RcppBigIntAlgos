#include "MultPoly.h"
#include <algorithm>
#include <utility>

namespace MPQS {

    bool SieveIndex::IsDivisible(std::uint32_t pri, std::uint32_t ind) const {
        return !((ind_1 + ind) % pri && (ind_2 + ind) % pri);
    }

    void SieveIndex::InitialSet(int temp, int q, int myMin,
                                int myMax, int pri, int vecMaxSize) {

        ind_1 = (temp) ? ((myMin > q) ? myMin - q : pri + myMin - q) : temp;
        ind_2 = (temp) ? ((myMax > q) ? myMax - q : pri + myMax - q) :
            (q == myMin) ? (myMax - myMin) : pri - (myMax - myMin);

        int next_ind_1 = ((ind_1 - vecMaxSize) % pri) + pri;
        offset = (next_ind_1 > ind_1) ? next_ind_1 - ind_1 :
            pri - ind_1 + next_ind_1;
    }

    void SieveIndex::SmallSieve(std::vector<logType> &myLogs, int vecMaxSize,
                                int pri, logType LnFB) {

        for (int j = ind_1; j < vecMaxSize; j += pri)
            myLogs[j] += LnFB;

        for (int j = ind_2; j < vecMaxSize; j += pri)
            myLogs[j] += LnFB;

        ind_1 = (ind_1 + offset >= pri) ? ind_1 + offset - pri : ind_1 + offset;
        ind_2 = (ind_2 + offset >= pri) ? ind_2 + offset - pri : ind_2 + offset;
    }

    void SieveIndex::LargeSieve(std::vector<logType> &myLogs,
                                int vecMaxSize, int pri, logType LnFB) {

        if (ind_1 < vecMaxSize) {
            myLogs[ind_1] += LnFB;
            ind_1 += (pri - vecMaxSize);
        } else {
            ind_1 -= vecMaxSize;
        }

        if (ind_2 < vecMaxSize) {
            myLogs[ind_2] += LnFB;
            ind_2 += (pri - vecMaxSize);
        } else {
            ind_2 -= vecMaxSize;
        }
    }

    void SieveListsInit(const std::vector<int> &facBase,
                        const std::vector<logType> &LnFB,
                        const std::vector<std::size_t> &SieveDist,
                        std::vector<logType> &myLogs,
                        std::vector<SieveIndex> &myStart,
                        const mpz_class &VarA, const mpz_class &VarB,
                        std::size_t strt,
                        int LowBound, int vecMaxSize) {

        for (std::size_t i = strt, facSize = facBase.size();
             i < facSize; ++i) {
            const int pri = facBase[i];
            const int AUtil = int_invert(mpz_fdiv_ui(VarA.get_mpz_t(), pri), pri);
            const std::int64_t b = mpz_fdiv_ui(VarB.get_mpz_t(), pri);
            const std::int64_t root = SieveDist[i];

            // Residues are below pri <= INT_MAX, so signed products fit int64_t.
            int myMin = ((root - b) * AUtil) % pri;
            int myMax = ((pri - root - b) * AUtil) % pri;
            if (myMin < 0) {myMin += pri;}
            if (myMax < 0) {myMax += pri;}

            const int q = (LowBound % pri) + pri;
            // NextPrime exceeds every factor-base prime, so A = NextPrime^2
            // is invertible modulo pri. Since A*Q(x) = (A*x + B)^2 - N and
            // +/-root are all square roots of N modulo pri, these are all
            // roots of Q modulo pri. Test the normalized lower-bound residue,
            // but keep the original q for InitialSet's offsets.
            const int residue = q % pri;
            const bool qAtLowBoundNonzero = residue != myMin && residue != myMax;
            if (myMin > myMax) {std::swap(myMin, myMax);}

            myStart[i].InitialSet(qAtLowBoundNonzero, q, myMin,
                                  myMax, pri, vecMaxSize);

            if (pri < vecMaxSize) {
                myStart[i].SmallSieve(myLogs, vecMaxSize, pri, LnFB[i]);
            } else {
                myStart[i].LargeSieve(myLogs, vecMaxSize, pri, LnFB[i]);
            }
        }
    }

    void SinglePoly(const std::vector<std::size_t> &SieveDist,
                    const std::vector<int> &facBase,
                    const std::vector<logType> &LnFB, vec2dint &powsOfSmooths,
                    vec2dint &powsOfPartials, std::vector<SieveIndex> &myStart,
                    hash64partial &pendingPartials,
                    std::vector<mpz_class> &smoothInterval,
                    std::vector<uint64_t> &largeCoFactors,
                    std::vector<mpz_class> &partialInterval,
                    const mpz_class &NextPrime, const mpz_class &myNum,
                    int LowBound, logType theCut, int TwiceLenB, int mpzFacSize,
                    int vecMaxSize, std::size_t strt, std::size_t vecMaxStrt) {

        mpz_class VarA, VarB, VarC, IntVal;
        TonelliShanksC(myNum, NextPrime, VarC);

        IntVal = VarC * 2u;
        mpz_invert(IntVal.get_mpz_t(),
                   IntVal.get_mpz_t(),
                   NextPrime.get_mpz_t());

        VarA = NextPrime * NextPrime;
        VarB = (IntVal * (myNum - VarC * VarC) + VarC) % VarA;
        VarC = (VarB * VarB - myNum) / VarA;

        std::vector<logType> myLogs(vecMaxSize);

        SieveListsInit(facBase, LnFB, SieveDist, myLogs ,myStart,
                       VarA, VarB, strt, LowBound, vecMaxSize);

        for (int chunk = 0; chunk < TwiceLenB; chunk += vecMaxSize) {
            std::vector<int> largeLogs;

            // Most blocks contain no candidates. The maximum reduction can
            // vectorize; only promising blocks need the ordered scalar scan.
            for (int first = 0; first < vecMaxSize;) {
                const int last = first + std::min(128, vecMaxSize - first);
                logType maximum = 0;

                for (int i = first; i < last; ++i) {
                    maximum = std::max(maximum, myLogs[i]);
                }

                if (maximum > theCut) {
                    for (int i = first; i < last; ++i) {
                        if (myLogs[i] > theCut) largeLogs.push_back(i + chunk);
                    }
                }

                first = last;
            }

            for (const auto lrgLog: largeLogs) {
                std::vector<int> primeIndexVec = {mpzFacSize, mpzFacSize};
                const int myIntVal = LowBound + lrgLog;

                IntVal = (VarA * myIntVal) * myIntVal +
                    (VarB * myIntVal) * 2 + VarC;

                // If Negative, we push zero (i.e. the index referring to -1)
                if (sgn(IntVal) < 0) {
                    IntVal = abs(IntVal);
                    primeIndexVec.push_back(0);
                }

                for (std::size_t j = 0; j < strt; ++j) {
                    while (mpz_divisible_ui_p(IntVal.get_mpz_t(),
                                              facBase[j])) {
                        mpz_divexact_ui(IntVal.get_mpz_t(),
                                        IntVal.get_mpz_t(), facBase[j]);
                        primeIndexVec.push_back(j + 1);
                    }
                }

                for (std::uint32_t j = strt, facSize = facBase.size(),
                     ind = vecMaxSize - (lrgLog - chunk); j < facSize; ++j) {
                    if (myStart[j].IsDivisible(facBase[j], ind)) {
                        do {
                            IntVal /= facBase[j];
                            primeIndexVec.push_back(j + 1);
                        } while (mpz_divisible_ui_p(IntVal.get_mpz_t(),
                                                    facBase[j]));
                    }
                }

                if (cmp(IntVal, 1u) == 0) {
                    // Found a smooth number
                    smoothInterval.push_back(VarA * myIntVal + VarB);
                    powsOfSmooths.push_back(std::move(primeIndexVec));
                } else if (cmp(IntVal, Significand53) < 0) {
                    const uint64_t myKey = static_cast<uint64_t>(
                        IntVal.get_d()
                    );

                    auto pFacIt = pendingPartials.find(myKey);

                    if (pFacIt != pendingPartials.end()) {
                        largeCoFactors.push_back(myKey);
                        primeIndexVec.insert(primeIndexVec.begin(),
                                             pFacIt->second.factorIndices.cbegin(),
                                             pFacIt->second.factorIndices.cend());

                        powsOfPartials.push_back(std::move(primeIndexVec));
                        partialInterval.push_back((VarA * myIntVal + VarB) *
                                                  pFacIt->second.interval);

                        pendingPartials.erase(pFacIt);
                    } else {
                        pendingPartials.emplace(myKey, PendingPartial{
                            std::move(primeIndexVec), VarA * myIntVal + VarB
                        });
                    }
                }
            }

            if (chunk + vecMaxSize < TwiceLenB) {
                std::fill(myLogs.begin(), myLogs.end(),
                          static_cast<logType>(0));

                for (std::size_t i = strt; i < vecMaxStrt; ++i) {
                    myStart[i].SmallSieve(
                        myLogs, vecMaxSize, facBase[i], LnFB[i]
                    );
                }

                for (std::size_t i = vecMaxStrt, facSize = facBase.size();
                     i < facSize; ++i) {
                    myStart[i].LargeSieve(
                        myLogs, vecMaxSize, facBase[i], LnFB[i]
                    );
                }
            }
        }
    }
}
