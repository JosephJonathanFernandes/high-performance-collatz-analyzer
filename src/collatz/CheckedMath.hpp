#pragma once

#include <cstdint>
#include <climits>
#include <stdexcept>
#include <string>

namespace collatz {

#if defined(__SIZEOF_INT128__)
__extension__ using u128 = unsigned __int128;
__extension__ using i128 = __int128;
#else
#error "CheckedMath requires 128-bit integer support (__int128 / unsigned __int128)."
#endif

static constexpr long long MAX_SAFE_3N1_I64 = (LLONG_MAX - 1LL) / 3LL;
static constexpr uint64_t  MAX_SAFE_3N1_U64 = (UINT64_MAX - 1ULL) / 3ULL;
static constexpr u128      U128_MAX_VAL     = ~static_cast<u128>(0);
static constexpr u128      MAX_SAFE_3N1_U128 = (U128_MAX_VAL - 1u) / 3u;

/**
 * @brief Checked 3*n + 1 for signed 64-bit long long. Aborts loudly via std::overflow_error
 *        before signed-overflow UB can occur.
 */
inline long long checked_3n_plus_1_i64(long long n) {
    if (n < 0 || n > MAX_SAFE_3N1_I64) [[unlikely]] {
        throw std::overflow_error(
            "64-bit signed overflow in 3*n + 1 at n = " + std::to_string(n) +
            " (max safe input = " + std::to_string(MAX_SAFE_3N1_I64) + ")");
    }
    return n * 3LL + 1LL;
}

/**
 * @brief Checked 3*n + 1 for unsigned 64-bit uint64_t / unsigned long long.
 *        Aborts loudly via std::overflow_error instead of silent mod-2^64 wraparound.
 */
inline uint64_t checked_3n_plus_1_u64(uint64_t n) {
    if (n > MAX_SAFE_3N1_U64) [[unlikely]] {
        throw std::overflow_error(
            "64-bit unsigned overflow in 3*n + 1 at n = " + std::to_string(n) +
            " (max safe input = " + std::to_string(MAX_SAFE_3N1_U64) +
            "). Use 128-bit FastSyracuseEngine / RecordSieveAnalyzer for large N.");
    }
    return n * 3ULL + 1ULL;
}

/**
 * @brief Checked 3*n + 1 for unsigned 128-bit u128.
 */
inline u128 checked_3n_plus_1_u128(u128 n) {
    if (n > MAX_SAFE_3N1_U128) [[unlikely]] {
        throw std::overflow_error("128-bit unsigned overflow in 3*n + 1");
    }
    return n * 3u + 1u;
}

} // namespace collatz
