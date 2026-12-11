#include "cpp11/R.hpp"
#include "SolutionSearch.h"
#include "StatsUtils.h"
#include <cstdint>
#include <functional>
#include <random>
#include <stdexcept>
#include <thread>

using BasisMask = std::uint64_t;

void InitializeFreeMat(const std::vector<std::size_t> &freeVariables,
                       std::vector<BasisMask> &freeMat, std::size_t basisWords) {

    constexpr std::size_t bits = std::numeric_limits<BasisMask>::digits;
    // One unit free-coordinate assignment per basis vector, packed by relation.

    for (std::size_t i = 0; i < freeVariables.size(); ++i) {
        const std::size_t column = freeVariables[i] * basisWords + i / bits;
        freeMat[column] = BasisMask{1} << (i % bits);
    }
}

void ProcessFreeMat(const std::vector<std::bitset<wordSize>> &nullMat,
                    const std::vector<std::size_t> &myCols,
                    std::vector<BasisMask> &freeMat,
                    std::size_t newNrow, std::size_t nCols,
                    std::size_t basisWords) {

    const std::size_t adjustedCols = (nCols + wordSize - 1) / wordSize;

    // Reduced pivot columns occupy [0, newNrow); myCols maps reduced columns
    // to original relation indices, each occupying basisWords in freeMat.
    // Pivot masks start at zero; reverse traversal solves later pivots before
    // their masks are XORed into earlier ones.
    for (std::size_t i = newNrow; i-- > 0;) {
        for (std::size_t j = i + 1, myRow = i * adjustedCols; j < nCols; ++j) {
            if (nullMat[myRow + j / wordSize].test(j % wordSize)) {
                const std::size_t pivot = myCols[i] * basisWords;
                const std::size_t column = myCols[j] * basisWords;
                for (std::size_t word = 0; word < basisWords; ++word) {
                    freeMat[pivot + word] ^= freeMat[column + word];
                }
            }
        }
    }
}

void GetSolution(const std::vector<BasisMask> &freeMat,
                 const std::vector<std::uint8_t> &mat,
                 const std::vector<mpz_class> &mpzFacBase,
                 const RelationIntervals &testInterval,
                 std::vector<mpz_class> &factors, const mpz_class &myNum,
                 std::size_t nCols, std::size_t matNCols,
                 const BasisMask *selection, std::size_t basisWords,
                 std::size_t threadInd, std::vector<char> &res) {

    std::vector<std::size_t> ansVec;
    res[threadInd] = 0;

    for (std::size_t k = 0; k < nCols; ++k) {
        BasisMask selected = 0;
        for (std::size_t word = 0; word < basisWords; ++word) {
            selected ^= freeMat[k * basisWords + word] & selection[word];
        }
        if (std::bitset<std::numeric_limits<BasisMask>::digits>(
                selected).count() % 2u) {
            ansVec.push_back(k);
        }
    }

    if (!ansVec.empty()) {
        std::size_t myCheck = 0;
        std::vector<std::size_t> yExponents(matNCols, 0);

        for (const auto aV: ansVec) {
            for (std::size_t j = 0; j < matNCols; ++j) {
                yExponents[j] += mat[aV * matNCols + j];
            }
        }

        for (std::size_t j = 0; j < matNCols; ++j) {
            myCheck += (yExponents[j] % 2u);
            yExponents[j] >>= 1;
        }

        if (myCheck == 0) {
            mpz_class mpzTemp1, mpzTemp2, xMpz, yMpz;
            const std::size_t exactPowerBits = 4 * mpz_sizeinbase(myNum.get_mpz_t(), 2);
            xMpz = 1;
            yMpz = 1;

            for (const auto aV: ansVec) {
                xMpz *= testInterval[aV];
                xMpz %= myNum;
            }

            for (std::size_t j = 1; j < yExponents.size(); ++j) {
                if (yExponents[j] == 0) {
                    continue;
                }

                // Keep small powers exact; use modular exponentiation once the
                // estimate exceeds four times the modulus bit length.
                if (yExponents[j] > 2 && yExponents[j] > exactPowerBits /
                        mpz_sizeinbase(mpzFacBase[j - 1].get_mpz_t(), 2)) {
                    mpz_powm_ui(mpzTemp1.get_mpz_t(),
                                mpzFacBase[j - 1].get_mpz_t(), yExponents[j],
                                myNum.get_mpz_t());
                } else {
                    mpz_pow_ui(mpzTemp1.get_mpz_t(),
                               mpzFacBase[j - 1].get_mpz_t(), yExponents[j]);
                }
                yMpz *= mpzTemp1;
                yMpz %= myNum;
            }

            mpzTemp1 = gcd(xMpz - yMpz, myNum);
            if (cmp(mpzTemp1, 1) == 0 || cmp(mpzTemp1, myNum) == 0) {
                mpzTemp1 = gcd(xMpz + yMpz, myNum);
            }

            if (cmp(mpzTemp1, 1) > 0 && cmp(mpzTemp1, myNum) < 0) {
                // The two gcds need not be complementary when X shares a
                // factor with N. Divide by the proper divisor instead.
                mpz_divexact(mpzTemp2.get_mpz_t(), myNum.get_mpz_t(), mpzTemp1.get_mpz_t());
                if (cmp(mpzTemp1, mpzTemp2) < 0) {
                    factors[threadInd * 2] = mpzTemp1;
                    factors[threadInd * 2 + 1] = mpzTemp2;
                } else {
                    factors[threadInd * 2 + 1] = mpzTemp1;
                    factors[threadInd * 2] = mpzTemp2;
                }

                res[threadInd] = 1;
            }
        }
    }
}

void SolutionSearchIntervals(const std::vector<std::uint8_t> &mat, std::size_t matNRows,
                    std::size_t matNCols, const mpz_class &myNum,
                    const std::vector<mpz_class> &mpzFacBase,
                    const RelationIntervals &testInterval,
                    std::vector<mpz_class> &factors,
                    std::size_t nThreads, bool bShowStats) {

    const auto t0 = std::chrono::steady_clock::now();

    if (bShowStats) {
        Rprintf("|  Mat Algebra Time  |    Mat Dimension   |\n"
                "|--------------------|--------------------|\n");
        TwoColumnStats(
            std::chrono::steady_clock::now() - t0, matNCols, matNRows
        );
    }

    // No relation columns means there can be no dependency.
    if (matNRows == 0) {
        if (bShowStats) Rprintf("\n\n");
        return;
    }

    const std::size_t matSize = mat.size();
    const std::size_t nCols = matNRows;
    const std::size_t adjustedCols = (nCols + wordSize - 1) / wordSize;
    std::size_t nRows = 0;

    std::vector<std::bitset<wordSize>> nullMat;
    const std::size_t maxNullSize = (matSize + wordSize - 1u) / wordSize;
    nullMat.reserve(maxNullSize);

    for (std::size_t j = 0; j < matNCols; ++j) {
        std::size_t i = 0;

        while ((i < matSize) && ((mat[i + j] % 2u) == 0)) {
            i += matNCols;
        }

        if (i < matSize) {
            for (std::size_t k = 0; k < matSize;) {
                std::bitset<wordSize> num;

                for (std::size_t r = 0; r < wordSize && k < matSize;
                    ++r, k += matNCols) {

                    if (mat[k + j] % 2u) {
                        num.set(r);
                    }
                }

                nullMat.push_back(num);
            }

            ++nRows;
        }
    }

    std::vector<std::size_t> myCols(nCols, 0);
    std::iota(myCols.begin(), myCols.end(), 0);

    if (bShowStats) {
        TwoColumnStats(std::chrono::steady_clock::now() - t0, nRows, nCols);
    }

    ReduceMatrix(nullMat, myCols, nCols, nRows);

    if (bShowStats) {
        TwoColumnStats(std::chrono::steady_clock::now() - t0, nRows, nCols);
    }

    const std::size_t newNrow =  nullMat.size() / adjustedCols;
    std::vector<std::size_t> freeVariables;

    if (nCols > newNrow) {
        for (std::size_t i = newNrow; i < nCols; ++i) {
            freeVariables.push_back(myCols[i]);
        }

        std::sort(freeVariables.begin(), freeVariables.end());

        const std::size_t lenFree = freeVariables.size();
        constexpr std::size_t bits = std::numeric_limits<BasisMask>::digits;
        const std::size_t basisWords = lenFree / bits + (lenFree % bits != 0);
        std::vector<BasisMask> freeMat;
        if (nCols > freeMat.max_size() / basisWords) {
            throw std::length_error("The nullspace basis is too large to represent");
        }
        freeMat.resize(nCols * basisWords);
        InitializeFreeMat(freeVariables, freeMat, basisWords);
        ProcessFreeMat(nullMat, myCols, freeMat, newNrow, nCols, basisWords);

        // Only the packed basis is needed during reconstruction.
        std::vector<std::bitset<wordSize>>().swap(nullMat);
        std::vector<std::size_t>().swap(myCols);
        mpz_class cppNum(myNum);

        // Saturate before shifting by the mask width or more.
        const BasisMask myLim =
            lenFree >= std::numeric_limits<BasisMask>::digits ?
            std::numeric_limits<BasisMask>::max() :
            (BasisMask{1} << lenFree) - BasisMask{1};

        const std::size_t attemptLimit = std::min<BasisMask>(myLim, oneThousand);
        // Public callers reject zero; keep the native helper safe as well.
        const std::size_t activeThreads = std::max<std::size_t>(
            1, std::min(nThreads, attemptLimit)
        );
        const std::size_t sampSize = activeThreads * (attemptLimit / activeThreads);

        bool bSuccess = false;
        std::mt19937 mersenne_engine(42);
        std::uniform_int_distribution<BasisMask> dist(1, myLim);

        auto gen = [&dist, &mersenne_engine](){
            return dist(mersenne_engine);
        };

        std::vector<BasisMask> sample(sampSize * basisWords);
        if (basisWords == 1) {
            std::generate(sample.begin(), sample.end(), gen);
        } else {
            // Sample coefficients only after constructing the full basis.
            // Individual words may be zero; exclude only the all-zero vector.
            std::uniform_int_distribution<BasisMask> wordDist(
                0, std::numeric_limits<BasisMask>::max()
            );
            const std::size_t tailBits = lenFree % bits;
            const BasisMask tailMask = tailBits ?
                (BasisMask{1} << tailBits) - 1 :
                std::numeric_limits<BasisMask>::max();
            for (std::size_t i = 0; i < sampSize; ++i) {
                auto first = sample.begin() + i * basisWords;
                auto last = first + basisWords;
                do {
                    std::generate(first, last, [&](){
                        return wordDist(mersenne_engine);
                    });
                    *(last - 1) &= tailMask;
                } while (std::all_of(first, last, [](BasisMask value){
                    return value == 0;
                }));
            }
        }

        if (bShowStats) {
            TwoColumnStats(
                std::chrono::steady_clock::now() - t0, nRows, nCols
            );
        }

        if (activeThreads > 1) {
            std::vector<mpz_class> vecFactors(activeThreads * 2);
            std::vector<char> res(activeThreads);

            for (std::size_t i = 0; i < sampSize && !bSuccess;) {
                std::vector<std::thread> myThreads;

                for (std::size_t thrd = 0; thrd < activeThreads; ++thrd, ++i) {
                    myThreads.emplace_back(
                        std::cref(GetSolution), std::cref(freeMat),
                        std::cref(mat),
                        std::cref(mpzFacBase), std::cref(testInterval),
                        std::ref(vecFactors), std::cref(cppNum), nCols,
                        matNCols, sample.data() + i * basisWords, basisWords,
                        thrd, std::ref(res)
                    );

                }

                for (auto &thr: myThreads) {
                    thr.join();
                }

                bSuccess = std::any_of(res.begin(), res.end(),
                                       [](char v) {return v;});
            }

            for (std::size_t j = 0; j < activeThreads; ++j) {
                if (res[j]) {
                    factors[0] = vecFactors[j * 2];
                    factors[1] = vecFactors[j * 2 + 1];
                    break;
                }
            }
        } else {
            std::vector<char> res(1, 0);

            for (std::size_t i = 0; i < sampSize && !res.front(); ++i) {
                GetSolution(freeMat, mat, mpzFacBase,
                            testInterval, factors, cppNum, nCols,
                            matNCols, sample.data() + i * basisWords, basisWords, 0, res);
            }
        }
    }

    if (bShowStats) {
        TwoColumnStats(std::chrono::steady_clock::now() - t0, nRows, nCols);
        Rprintf("\n\n");
    }
}

void SolutionSearch(const std::vector<std::uint8_t> &mat, std::size_t matNRows,
                    std::size_t matNCols, const mpz_class &myNum,
                    const std::vector<mpz_class> &mpzFacBase,
                    const std::vector<mpz_class> &testInterval,
                    std::vector<mpz_class> &factors,
                    std::size_t nThreads, bool bShowStats) {
    SolutionSearchIntervals(mat, matNRows, matNCols, myNum, mpzFacBase,
                   RelationIntervals(testInterval), factors, nThreads, bShowStats);
}
