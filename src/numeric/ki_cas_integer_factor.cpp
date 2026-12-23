#include "ki_cas_integer_factor.h"

#include "ki_cas_big_num_wrapper.h"
#include "ki_cas_test_hooks.h"

#include <algorithm>
#include <flint/fmpz.h>
#include <flint/fmpz_factor.h>
#if FLINT_BITS >= 64
#include <flint/ulong_extras.h>
#endif

namespace KiCAS2 {

size_t factorU64(uint64_t n, PrimePower out[kMaxU64PrimeFactors]) {
    ASSERT(n >= 1);
    if(n == 1) return 0;

    if(n < kSmallestPrimeFactor.size()){
        size_t count = 0;
        uint32_t v = static_cast<uint32_t>(n);
        while(v > 1){
            const uint8_t p = kSmallestPrimeFactor[v];
            uint32_t e = 1;
            v /= p;
            while(v > 1 && kSmallestPrimeFactor[v] == p){
                ++e;
                v /= p;
            }
            out[count++] = PrimePower{p, e};
        }
        return count;
    }

#if FLINT_BITS >= 64
    n_factor_t factors;
    n_factor_init(&factors);
    n_factor(&factors, static_cast<ulong>(n), 1);

    const size_t count = static_cast<size_t>(factors.num);
    ASSERT(count <= kMaxU64PrimeFactors);
    for(size_t i = 0; i < count; ++i)
        out[i] = PrimePower{static_cast<uint64_t>(factors.p[i]), static_cast<uint32_t>(factors.exp[i])};
    std::sort(out, out + count,
        [](const PrimePower& a, const PrimePower& b) { return a.prime < b.prime; });
    return count;
#else
    // 32-bit platform where flint's ulong is 32-bit: delegate to fmpz_factor.
    fmpz_t f;
    fmpz_init(f);
    fmpz_set_ui(f, static_cast<ulong>(n >> 32));
    fmpz_mul_2exp(f, f, 32);
    fmpz_add_ui(f, f, static_cast<ulong>(n & 0xFFFFFFFFULL));

    fmpz_factor_t factors;
    fmpz_factor_init(factors);
    fmpz_factor(factors, f);

    const size_t count = static_cast<size_t>(factors->num);
    ASSERT(count <= kMaxU64PrimeFactors);
    for(size_t i = 0; i < count; ++i){
        mpz_t tmp;
        mpz_init(tmp);
        fmpz_get_mpz(tmp, factors->p + i);
        const uint64_t prime = mpz_get_u64(*tmp);
        mpz_clear(tmp);
        out[i] = PrimePower{prime, static_cast<uint32_t>(factors->exp[i])};
    }
    fmpz_factor_clear(factors);
    fmpz_clear(f);

    std::sort(out, out + count,
        [](const PrimePower& a, const PrimePower& b) { return a.prime < b.prime; });
    return count;
#endif
}

void factorU64(uint64_t n, std::vector<PrimePower>& out) {
    PrimePower buf[kMaxU64PrimeFactors];
    const size_t count = factorU64(n, buf);
    out.insert(out.end(), buf, buf + count);
}

bool factorMpzIfU64Primes(const __mpz_struct& n, std::vector<PrimePower>& out) {
    ASSERT(mpz_sgn(&n) > 0);
    if(mpz_cmp_ui(&n, 1) == 0) return true;

    fmpz_t f;
    fmpz_init(f);
    fmpz_set_mpz(f, &n);

    fmpz_factor_t factors;
    fmpz_factor_init(factors);
    fmpz_factor(factors, f);

    const size_t start = out.size();
    bool ok = true;
    for(slong i = 0; i < factors->num; ++i){
        if(fmpz_sizeinbase(factors->p + i, 2) > 64){
            ok = false;
            break;
        }
        uint64_t prime = 0;
        if constexpr (sizeof(ulong) >= sizeof(uint64_t)){
            prime = static_cast<uint64_t>(fmpz_get_ui(factors->p + i));
        }else{
            mpz_t tmp;
            mpz_init(tmp);
            fmpz_get_mpz(tmp, factors->p + i);
            prime = mpz_get_u64(*tmp);
            mpz_clear(tmp);
        }
        out.push_back(PrimePower{prime, static_cast<uint32_t>(factors->exp[i])});
    }

    fmpz_factor_clear(factors);
    fmpz_clear(f);

    if(!ok){
        out.resize(start);
        return false;
    }

    std::sort(out.begin() + static_cast<ptrdiff_t>(start), out.end(),
        [](const PrimePower& a, const PrimePower& b) { return a.prime < b.prime; });
    return true;
}

}  // namespace KiCAS2
