#ifndef KI_CAS_INTEGER_FACTOR_H
#define KI_CAS_INTEGER_FACTOR_H

#include <array>
#include <cstdint>
#include <gmp.h>
#include <vector>

namespace KiCAS2 {

struct PrimePower {
    uint64_t prime;
    uint32_t exp;

    bool operator==(const PrimePower&) const noexcept = default;
};

namespace detail {

consteval std::array<uint8_t, 256> buildSmallestPrimeFactorTable() noexcept {
    std::array<uint8_t, 256> spf{};
    spf[0] = 0;
    spf[1] = 1;
    for(uint32_t i = 2; i < 256; ++i){
        if(spf[i] == 0){
            spf[i] = static_cast<uint8_t>(i);
            for(uint32_t j = i * i; j < 256; j += i){
                if(spf[j] == 0) spf[j] = static_cast<uint8_t>(i);
            }
        }
    }
    return spf;
}

}  // namespace detail

/// 256-byte compile-time smallest-prime-factor table (4 cache lines, zero DLL calls for n <= 255).
inline constexpr std::array<uint8_t, 256> kSmallestPrimeFactor = detail::buildSmallestPrimeFactorTable();

/// Factor a positive 64-bit integer into ascending prime powers, appending to `out`.
/// Uses `kSmallestPrimeFactor` for n <= 255 and FLINT `n_factor` for larger values.
void factorU64(uint64_t n, std::vector<PrimePower>& out);

/// Factor a positive GMP integer using FLINT `fmpz_factor`, returning whether all prime factors fit in uint64_t.
/// Appends factors (in ascending prime order) to `out` when returning true.
bool factorMpzIfU64Primes(const __mpz_struct& n, std::vector<PrimePower>& out);

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_INTEGER_FACTOR_H
