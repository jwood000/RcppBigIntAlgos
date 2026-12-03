// Development-only allocator accounting. Run through the companion R script
// in a fresh, serial R process; never compile this into the package.
#include <cpp11.hpp>
#include <gmp.h>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <unordered_map>

namespace {
    using Allocate = void* (*)(std::size_t);
    using Reallocate = void* (*)(void*, std::size_t, std::size_t);
    using Free = void (*)(void*, std::size_t);

    Allocate originalAllocate = nullptr;
    Reallocate originalReallocate = nullptr;
    Free originalFree = nullptr;
    std::mutex counterMutex;
    std::unordered_map<void*, std::size_t> outstanding;
    bool installed = false;
    bool measuring = false;
    std::size_t allocations = 0;
    std::size_t reallocations = 0;
    std::size_t frees = 0;
    std::size_t bytes = 0;
    std::size_t sizeMismatches = 0;

    void record(void* ptr, std::size_t size) {
        if (!outstanding.emplace(ptr, size).second) {
            ++sizeMismatches;
            return;
        }
        bytes += size;
    }

    [[noreturn]] void counterFailure() noexcept {
        std::fputs("GMP allocation counter failed; aborting diagnostic process.\n", stderr);
        std::abort();
    }

    bool forget(void* ptr, std::size_t size) {
        const auto found = outstanding.find(ptr);
        if (found == outstanding.end()) {
            // Allocations made before this measurement are not ours to count.
            return false;
        }
        if (found->second != size) {
            ++sizeMismatches;
        }
        bytes -= found->second;
        outstanding.erase(found);
        return true;
    }

    void* countedAllocate(std::size_t size) noexcept {
        try {
            void* ptr = originalAllocate(size);
            if (!ptr) {
                counterFailure();
            }
            std::lock_guard<std::mutex> lock(counterMutex);
            if (measuring) {
                ++allocations;
                record(ptr, size);
            }
            return ptr;
        } catch (...) {
            // Never unwind a C++ bookkeeping exception through GMP's C code.
            counterFailure();
        }
    }

    void* countedReallocate(void* ptr, std::size_t oldSize, std::size_t newSize) noexcept {
        try {
            std::lock_guard<std::mutex> lock(counterMutex);
            const auto previous = outstanding.find(ptr);
            void* next = originalReallocate(ptr, oldSize, newSize);
            if (!next) {
                // Keep the original record intact; GMP callbacks cannot report
                // allocation failure by returning a null pointer.
                counterFailure();
            }
            const bool known = previous != outstanding.end();
            if (known) {
                if (previous->second != oldSize) {
                    ++sizeMismatches;
                }
                bytes -= previous->second;
                outstanding.erase(previous);
            }
            if (measuring) {
                ++reallocations;
            }
            if (measuring || known) {
                record(next, newSize);
            }
            return next;
        } catch (...) {
            counterFailure();
        }
    }

    void countedFree(void* ptr, std::size_t size) noexcept {
        try {
            {
                std::lock_guard<std::mutex> lock(counterMutex);
                if (forget(ptr, size)) {
                    ++frees;
                }
            }
            originalFree(ptr, size);
        } catch (...) {
            counterFailure();
        }
    }

    bool ownsCallbacks() {
        Allocate allocate;
        Reallocate reallocate;
        Free free;
        mp_get_memory_functions(&allocate, &reallocate, &free);
        return allocate == countedAllocate && reallocate == countedReallocate &&
            free == countedFree;
    }
}

[[cpp11::register]]
void install_gmp_counter() {
    if (installed) {
        cpp11::stop("GMP counter is already installed");
    }
    mp_get_memory_functions(&originalAllocate, &originalReallocate, &originalFree);
    // Every callback delegates to the previous allocator. Existing GMP objects
    // remain compatible when these wrappers are installed and later removed.
    mp_set_memory_functions(countedAllocate, countedReallocate, countedFree);
    installed = true;
}

[[cpp11::register]]
void start_gmp_measurement() {
    if (!installed || !ownsCallbacks() || measuring) {
        cpp11::stop("GMP counter is unavailable or a measurement is active");
    }
    std::lock_guard<std::mutex> lock(counterMutex);
    // Reset bookkeeping only. Never free target allocations from this tool.
    outstanding.clear();
    allocations = reallocations = frees = bytes = sizeMismatches = 0;
    measuring = true;
}

[[cpp11::register]]
cpp11::writable::list stop_gmp_measurement() {
    if (!installed || !ownsCallbacks() || !measuring) {
        cpp11::stop("GMP counter is unavailable or no measurement is active");
    }
    std::array<double, 6> stats;
    {
        std::lock_guard<std::mutex> lock(counterMutex);
        measuring = false;
        stats = {{static_cast<double>(allocations), static_cast<double>(reallocations),
                  static_cast<double>(frees), static_cast<double>(outstanding.size()),
                  static_cast<double>(bytes), static_cast<double>(sizeMismatches)}};
    }
    // Release the lock before R allocations could trigger a finalizer.
    using namespace cpp11::literals;
    return {"allocations"_nm = stats[0], "reallocations"_nm = stats[1],
            "frees"_nm = stats[2], "blocks"_nm = stats[3],
            "bytes"_nm = stats[4], "size_mismatches"_nm = stats[5]};
}

[[cpp11::register]]
void restore_gmp_allocator() {
    if (!installed) {
        return;
    }
    if (!ownsCallbacks()) {
        cpp11::stop("Another component replaced the GMP allocator callbacks");
    }
    mp_set_memory_functions(originalAllocate, originalReallocate, originalFree);
    std::lock_guard<std::mutex> lock(counterMutex);
    measuring = false;
    outstanding.clear();
    installed = false;
}
