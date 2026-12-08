// Description:
//     myMergeSort keeps the GMP integers in place and merges their indices.
//     The returned index vector determines the output order without copying
//     the large integer values stored in the mpz_class vector.
//
// Date Created: 10/06/17
// Date Last modified: Time-stamp: <2020-09-14 jwood000>
//
// Author Joseph Wood. Original C code from libgmp.
//    See factor.cc from the R gmp package for more details.
//
// Note Licence: GPL (>=) 2

#include "cpp11/raws.hpp"
#include "DivisorsUtils.h"
#include "PrimeFactorUtils.h"
#include <algorithm>
#include <cstdint>
#include <limits>

namespace {
    void CheckDivisorElementSize(std::size_t bits) {
        const std::size_t words = bits / numb + (bits % numb != 0);
        // rawExport returns an int byte count, including the two-word header.
        if (words > std::size_t(std::numeric_limits<int>::max()) / intSize - 2) {
            cpp11::stop("The divisor result is too large to represent");
        }
    }

    std::size_t CheckedDivisorOutputSize(std::uint64_t payload, std::size_t copies) {
        // The final element count (including negative counterparts) and each
        // element's bytes are capped at INT_MAX. With R's 32-bit ints, the total
        // including the header is below 2^62, so this arithmetic cannot overflow.
        const std::uint64_t total = intSize + copies * payload;
        const std::size_t maxBytes = std::min(
            std::size_t(R_XLEN_T_MAX), std::numeric_limits<std::size_t>::max()
        );

        if (total > maxBytes) {
            cpp11::stop("The divisor result is too large to represent");
        }

        return static_cast<std::size_t>(total);
    }
} // namespace

std::vector<int> myMergeSort(const std::vector<mpz_class> &arr,
                             const std::vector<int> &indPass,
                             std::size_t numSecs, std::size_t secSize) {

    std::size_t count = 0;
    const std::size_t totalSize  = numSecs * secSize;

    int tempSize = totalSize;
    std::vector<int> leftOver;
    std::vector<int> myInd(totalSize);

    for (std::size_t i = 0; i < secSize; ++i) {
        myInd[i] = indPass[i];
    }

    for (std::size_t i = secSize; i < totalSize; ++i) {
        myInd[i] = i;
    }

    leftOver.reserve(numSecs / 2);

    while (numSecs > 1) {
        if (numSecs % 2 != 0) {
            leftOver.push_back(tempSize);
            tempSize -= static_cast<int>(secSize);
        }

        std::vector<int> endPoints(numSecs);

        for (std::size_t i = 0; i < numSecs; ++i) {
            endPoints[i] = secSize * (i + 1);
        }

        secSize *= 2;
        std::size_t k = numSecs / 2;

        int lim = (k < 2) ? k : 2;
        std::vector<int> tempInd(secSize);

        for (int x = 0, i = 0, left = 0; i < lim; ++i) {
            count = 0;
            int y = endPoints[2 * i];
            std::fill(tempInd.begin(), tempInd.end(), 0);

            while (x < endPoints[2 * i] && y < endPoints[2 * i + 1]) {
                if (arr[myInd[x]] < arr[myInd[y]]) {
                    tempInd[count] = myInd[x];
                    ++x;
                } else {
                    tempInd[count] = myInd[y];
                    ++y;
                }

                ++count;
            }

            for (std::size_t j = 0; j < count; ++j) {
                myInd[left + j] = tempInd[j];
            }

            x = left = endPoints[2 * i + 1];
        }

        if (k > 2) {
            for (std::size_t i = 2; i < k; ++i) {
                const int x = endPoints[2 * i - 1];
                const int y = x - secSize;

                for (std::size_t j = 0; j < count; ++j) {
                    myInd[x + j] = tempInd[j] + y;
                }
            }
        }

        numSecs /= 2;
    }

    const int LOSize = leftOver.size();

    if (LOSize > 0) {
        for (int j = LOSize - 1; j >= 0; --j) {
            int x = count = 0;
            int y = tempSize;
            std::vector<int> tempInd(leftOver[j]);

            while (x < tempSize && y < leftOver[j]) {
                if (arr[myInd[x]] < arr[myInd[y]]) {
                    tempInd[count] = myInd[x];
                    ++x;
                } else {
                    tempInd[count] = myInd[y];
                    ++y;
                }

                ++count;
            }

            for (std::size_t r = 0; r < count; ++r) {
                myInd[r] = tempInd[r];
            }

            tempSize = leftOver[j];
        }
    }

    return myInd;
}

SEXP FactorNum(mpz_class &val, std::size_t nThreads,
               bool bShowStats, bool bSkipPR, bool bSkipECM) {

    // Units have no prime factors to sort or expand into divisors.
    if (mpz_cmpabs_ui(val.get_mpz_t(), 1) == 0) {
        const int numFacs = (sgn(val) < 0) ? 2 : 1;
        mpz_class mpzOne = 1;
        cpp11::writable::raws myFacs(intSize * (1 + 3 * numFacs));

        char* r = (char*) (RAW(myFacs));
        ((int*) (r))[0] = numFacs;
        std::size_t pos = intSize;

        if (numFacs == 2) {
            pos += CppConvert::rawExport(
                &r[pos], val.get_mpz_t(), intSize * 3
            );
        }

        CppConvert::rawExport(&r[pos], mpzOne.get_mpz_t(), intSize * 3);
        Rf_setAttrib(myFacs, R_ClassSymbol, Rf_mkString("bigz"));
        return myFacs;
    } else {
        const int mySgn = sgn(val);
        bool isNegative = false;

        std::vector<std::size_t> lengths;
        std::vector<mpz_class> primeFacs;

        if (mySgn == 0) {
            cpp11::stop("Cannot factorize 0");
        }

        if (mySgn < 0) {
            val = abs(val);
            isNegative = true;
        }

        // abs(val) is the largest divisor and is itself part of the output.
        // Validate it before factorization changes val; every divisor then fits.
        CheckDivisorElementSize(mpz_sizeinbase(val.get_mpz_t(), 2));

        if (mpz_sizeinbase(val.get_mpz_t(), 10) > 23) {
            QuadSieveHelper(val, primeFacs, lengths, nThreads,
                            bShowStats, bSkipPR, bSkipECM);
        } else {
            GetPrimeFactors(val, primeFacs, lengths);
        }

        CppConvert::QuickSort(primeFacs, 0, lengths.size() - 1, lengths);
        std::size_t numFacs = 1;
        const std::size_t copies = isNegative ? 2 : 1;
        // Both the bigz element-count header and the merge indices are ints.
        const std::size_t maxFacs = std::min(
            std::size_t(std::numeric_limits<int>::max()) / copies,
            std::vector<mpz_class>().max_size()
        );

        for (const auto exponent : lengths) {
            if (exponent >= maxFacs || numFacs > maxFacs / (exponent + 1)) {
                cpp11::stop("The divisor result is too large to represent");
            }

            numFacs *= (exponent + 1);
        }

        std::vector<int> myIndex(lengths[0] + 1);
        std::vector<mpz_class> myMPZ(numFacs);
        mpz_class myPow;
        myMPZ[0] = 1;

        for (std::size_t i = 1; i <= lengths[0]; ++i) {
            myMPZ[i] = myMPZ[i - 1] * primeFacs[0];
            myIndex[i] = i;
        }

        for (std::size_t j = 1, facSize = 1; j < lengths.size(); ++j) {
            facSize *= (lengths[j - 1] + 1);
            myPow = 1;

            for (std::size_t i = 1; i <= lengths[j]; ++i) {
                myPow *= primeFacs[j];

                for (std::size_t k = 0, ind = i * facSize; k < facSize; ++k) {
                    myMPZ[ind + k] = myPow * myMPZ[myIndex[k]];
                }
            }

            myIndex = myMergeSort(
                myMPZ, myIndex, lengths[j] + 1, facSize
            );
        }

        std::uint64_t payload = 0;
        std::vector<std::size_t> mySizes(numFacs);

        // adding each bigint's needed size
        for (std::size_t i = 0; i < numFacs; ++i) {
            const std::size_t bits = mpz_sizeinbase(myMPZ[i].get_mpz_t(), 2);
            const std::size_t words = bits / numb + (bits % numb != 0);

            const std::size_t tempSize = intSize * (2 + words);
            payload += tempSize;
            mySizes[i] = tempSize;
        }
        const std::size_t size = CheckedDivisorOutputSize(payload, copies);

        if (!isNegative) {
            cpp11::writable::raws ansPos(size);

            char* rPos = (char*) (RAW(ansPos));
            ((int*) (rPos))[0] = numFacs; // first int is vector-size-header

            // current position in rPos[] (starting after vector-size-header)
            std::size_t posPos = intSize;

            for (std::size_t i = 0; i < numFacs; ++i) {
                posPos += CppConvert::rawExport(
                    &rPos[posPos], myMPZ[myIndex[i]].get_mpz_t(),
                    mySizes[myIndex[i]]
                );
            }

            Rf_setAttrib(ansPos, R_ClassSymbol, Rf_mkString("bigz"));
            return(ansPos);
        } else {
            cpp11::writable::raws ansNeg(size);
            char* rNeg = (char*) (RAW(ansNeg));

            // first int is vector-size-header
            ((int*) (rNeg))[0] = 2 * numFacs;

            // current position in rNeg[] (starting after vector-size-header)
            std::size_t posNeg = intSize;
            mpz_class myNegative;

            // First write out negative numbers in reverse "myIndex" order
            for (int i = numFacs - 1; i >= 0; --i) {
                myNegative = -myMPZ[myIndex[i]];
                posNeg += CppConvert::rawExport(
                    &rNeg[posNeg], myNegative.get_mpz_t(), mySizes[myIndex[i]]
                );
            }

            for (std::size_t i = 0; i < numFacs; ++i) {
                posNeg += CppConvert::rawExport(
                    &rNeg[posNeg], myMPZ[myIndex[i]].get_mpz_t(),
                    mySizes[myIndex[i]]
                );
            }

            Rf_setAttrib(ansNeg, R_ClassSymbol, Rf_mkString("bigz"));
            return(ansNeg);
        }
    }
}
