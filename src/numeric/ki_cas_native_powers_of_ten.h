#ifndef KI_CAS_NATIVE_POWERS_OF_TEN_H
#define KI_CAS_NATIVE_POWERS_OF_TEN_H

#include <cstdint>
#include <limits>

namespace KiCAS2 {

inline constexpr uint64_t powers_of_ten[] = {
    1uLL,
    10uLL,
    100uLL,
    1000uLL,
    10000uLL,
    100000uLL,
    1000000uLL,
    10000000uLL,
    100000000uLL,
    1000000000uLL,
    10000000000uLL,
    100000000000uLL,
    1000000000000uLL,
    10000000000000uLL,
    100000000000000uLL,
    1000000000000000uLL,
    10000000000000000uLL,
    100000000000000000uLL,
    1000000000000000000uLL,
    10000000000000000000uLL,
};

static_assert(sizeof(powers_of_ten) / sizeof(uint64_t) == std::numeric_limits<uint64_t>::digits10 + 1);

#define MAX_NATIVE_POWER_OF_TEN ((sizeof(powers_of_ten) / sizeof(uint64_t)) - 1)

}  // namespace KiCAS2

#endif  // KI_CAS_NATIVE_POWERS_OF_TEN_H
