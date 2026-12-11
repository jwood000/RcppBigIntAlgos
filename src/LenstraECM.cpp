#include <vector>
#include <gmpxx.h>
#include <thread>
#include <string>
#include <cmath>
#include <algorithm>
#include <functional>

constexpr std::size_t maxIterPerThrd = 70;
constexpr std::size_t minIterPerThrd = 10;

std::vector<unsigned long int> GenerateECMPrimes(std::size_t maxLoopIter) {
    if (maxLoopIter == 0) {
        return {};
    }

    unsigned long int bound = 8;
    unsigned long int nextBound = 13;

    for (std::size_t i = 1; i < maxLoopIter; ++i) {
        const unsigned long int previousNext = nextBound;
        nextBound += bound;
        bound = previousNext;
    }

    // The exponent loop reads one prime beyond those strictly below B1.
    // Include that sentinel even when the final B1 is itself prime.
    mpz_class sentinel = bound - 1;
    mpz_nextprime(sentinel.get_mpz_t(), sentinel.get_mpz_t());
    const unsigned long int upperBound = sentinel.get_ui();
    // Entry i represents the odd number 2*i + 1; handle prime 2 separately.
    std::vector<char> sieve((upperBound + 1) / 2, 1);
    sieve[0] = 0;

    for (unsigned long int p = 3; p <= upperBound / p; p += 2) {
        if (sieve[p / 2]) {
            for (unsigned long int multiple = p * p;
                 multiple <= upperBound; multiple += 2 * p) {
                sieve[multiple / 2] = 0;
            }
        }
    }

    std::vector<unsigned long int> primes;
    primes.reserve(1 + std::count(sieve.begin(), sieve.end(), char{1}));
    primes.push_back(2);

    for (unsigned long int p = 3; p <= upperBound; p += 2) {
        if (sieve[p / 2]) {
            primes.push_back(p);
        }
    }

    return primes;
}

// Scratch arguments t1-t4 must be distinct from each other and all inputs.
void ecm_add(const mpz_class &x1, const mpz_class &x2, const mpz_class &y1,
             const mpz_class &y2, const mpz_class &z1, const mpz_class &z2,
             const mpz_class &n, mpz_class &t1, mpz_class &t2,
             mpz_class &t3, mpz_class &t4) {

    // Reuse the caller's scratch space for both products' intermediate sums.
    t1 = x1 - x2;
    t3 = y1 + y2;
    t1 *= t3;
    t2 = x1 + x2;
    t4 = y1 - y2;
    t2 *= t4;
    t3 = t1 + t2;
    t4 = t1 - t2;

    t1 = (z2 * t3 * t3) % n;

    if (t1 < 0) {
        t1 += n;
    }

    t2 = (z1 * t4 * t4) % n;

    if (t2 < 0) {
        t2 += n;
    }
}

void ecm_double(const mpz_class &x1, const mpz_class &x2,
                const mpz_class &c1, const mpz_class &c2,
                const mpz_class &n, mpz_class &t1,
                mpz_class &t2, mpz_class &t3, mpz_class &t4) {

    t1 = x1 + x2;
    t1 *= t1;

    t2 = x1 - x2;
    t2 *= t2;

    t3 = t1 - t2;
    t4 = 4 * c2 * t2;

    t1 = (t1 * t4) % n;

    if (t1 < 0) {
        t1 += n;
    }

    t2 = (t3 * (t4 + c1 * t3)) % n;

    if (t2 < 0) {
        t2 += n;
    }
}

void ecm_multiply(const mpz_class &k, const mpz_class &z1,
                  const mpz_class &z2, const mpz_class &c1,
                  const mpz_class &c2, mpz_class &x1,
                  mpz_class &x2, const mpz_class &n, mpz_class &t1,
                  mpz_class &t2, mpz_class &t3, mpz_class &t4,
                  mpz_class &q1, mpz_class &q2) {
    q1 = x1;
    q2 = x2;

    ecm_double(x1, x2, c1, c2,
               n, t1, t2, t3, t4);

    x1 = t1;
    x2 = t2;

    // The initial points account for the leading bit; visit the rest in order.
    for (mp_bitcnt_t bit = mpz_sizeinbase(k.get_mpz_t(), 2) - 1; bit > 0;) {
        --bit;

        if (mpz_tstbit(k.get_mpz_t(), bit)) {
            ecm_add(x1, x2, q1, q2, z1,
                    z2, n, t1, t2, t3, t4);
            q1 = t1;
            q2 = t2;

            ecm_double(x1, x2, c1, c2,
                       n, t1, t2, t3, t4);
            x1 = t1;
            x2 = t2;
        } else {
            ecm_add(x1, x2, q1, q2, z1,
                    z2, n, t1, t2, t3, t4);
            x1 = t1;
            x2 = t2;

            ecm_double(q1, q2, c1, c2,
                       n, t1, t2, t3, t4);
            q1 = t1;
            q2 = t2;
        }
    }
}

void InnerLoop(std::size_t strt, std::size_t myEnd, const mpz_class &k,
               mpz_class &g, const mpz_class &n, std::vector<char> &res,
               int idx) {

    mpz_class u, v, x, z, t;
    mpz_class x1, x2, c1, c2, q1, q2;
    mpz_class t1, t2, t3, t4;

    for (unsigned long int s = strt; s < myEnd; ++s) {
        // Square in GMP: configured seeds reach 75,024, whose square exceeds
        // a 32-bit unsigned long on Windows.
        u = s;
        u *= s;
        u -= 5;
        v = 4 * s;

        x = u * u * u;
        z = v * v * v;
        t = v - u;

        mpz_powm_ui(t.get_mpz_t(), t.get_mpz_t(),
                    3, n.get_mpz_t());

        c1 = (t * (3 * u + v)) % n;
        c2 = (4 * x * v) % n;

        x1 = x;
        x2 = z;

        ecm_multiply(k, x1, x2, c1, c2, x, z,
                     n, t1, t2, t3, t4, q1, q2);
        g = gcd(q2, n);

        if (g > 1 && g < n) {
            res[idx] = 1;
            return void();
        }
    }

    res[idx] = 0;
}

void SetThreadsIters(int sectionLength,
                     std::size_t maxThreads,
                     std::size_t &nThrdsThisIter,
                     std::size_t &chunk) {

    if (sectionLength <= 0) {
        nThrdsThisIter = 0;
        chunk = 0;
        return;
    }

    const std::size_t available = sectionLength;
    // Native callers may request zero; every nonempty section needs a worker.
    maxThreads = std::max(std::size_t{1}, std::min(maxThreads, available));
    nThrdsThisIter = maxThreads;
    chunk = available / maxThreads;

    // Division preserves the strict thresholds without overflowing products.
    if ((available - 1) / maxIterPerThrd >= maxThreads) {
        chunk = maxIterPerThrd;
    } else if ((available - 1) / minIterPerThrd / maxThreads >= maxThreads) {
        chunk = available / maxThreads + (available % maxThreads != 0);
    } else {
        for (std::size_t thrd = 1; thrd <= maxThreads; ++thrd) {
            if (available / minIterPerThrd / thrd < thrd) {
                nThrdsThisIter = thrd;
                chunk = available / thrd + (available % thrd != 0);
                break;
            }
        }
    }
}

bool LenstraECM(const mpz_class &n, std::size_t maxLoopIter,
                const std::vector<unsigned long int> &primes,
                std::vector<mpz_class> &factors,
                std::size_t &numCurves, std::size_t nThreads) {

    unsigned long int B1 = 8;
    unsigned long int B2 = 13;
    bool factor_found = false;
    mpz_class k, g;

    for (std::size_t i = 0, j = 0;
         i < maxLoopIter && !factor_found; ++i, j = 0) {
        double p = primes[j++];
        k = 1;

        while (p < B1) {
            const double mypow = std::trunc(std::log(B1) / std::log(p));
            const double temp = std::trunc(std::pow(p, mypow));
            k *= temp;
            p = primes[j++];
        }

        std::size_t strt = B1;
        int sectionLength = B2 - B1;
        numCurves = B1;

        std::size_t nThrdsThisIter = 0;
        std::size_t chunk = 0;
        SetThreadsIters(sectionLength, nThreads, nThrdsThisIter, chunk);

        while (sectionLength > 0 && nThrdsThisIter > 1) {
            std::vector<std::thread> myThreads;
            std::vector<mpz_class> vecFactors(nThrdsThisIter);
            std::vector<char> vecSuccess(nThrdsThisIter);
            std::size_t myEnd = strt + chunk;

            for (std::size_t thrd = 0; thrd < (nThrdsThisIter - 1);
                 ++thrd, strt = myEnd, myEnd += chunk) {

                myThreads.emplace_back(
                    std::cref(InnerLoop), strt, myEnd, std::cref(k),
                    std::ref(vecFactors[thrd]), std::cref(n),
                    std::ref(vecSuccess), thrd
                );
            }

            const std::size_t lastEnd = (myEnd > B2) ? B2 : myEnd;

            myThreads.emplace_back(
                std::cref(InnerLoop), strt, lastEnd, std::cref(k),
                std::ref(vecFactors.back()), std::cref(n),
                std::ref(vecSuccess), nThrdsThisIter - 1
            );

            for (auto &thr: myThreads) {
                thr.join();
            }

            numCurves += ((nThrdsThisIter - 1) * chunk + lastEnd - strt);
            sectionLength -= ((nThrdsThisIter - 1) * chunk + lastEnd - strt);
            strt = myEnd;

            const bool bSuccess = std::any_of(
                vecSuccess.begin(), vecSuccess.end(), [](char vS) {return vS;}
            );

            if (bSuccess) {
                for (std::size_t thrd = 0; thrd < nThrdsThisIter; ++thrd) {
                    if (vecSuccess[thrd]) {
                        factors[0] = vecFactors[thrd];
                        factors[1] = n / vecFactors[thrd];
                    }
                }

                // All workers have joined; no further curves are needed.
                return true;
            }

            SetThreadsIters(sectionLength, nThreads, nThrdsThisIter, chunk);
        }

        if (sectionLength > 0) {
            std::vector<char> res(1);
            InnerLoop(strt, B2, k, g, n, res, 0);

            if (res.front()) {
                factors[0] = g;
                factors[1] = n / g;
                factor_found = true;
            }
        }

        double B_temp = B2;
        B2 += B1;
        B1 = B_temp;
    }

    return factor_found;
}
