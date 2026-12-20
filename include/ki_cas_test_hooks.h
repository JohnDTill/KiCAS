#ifndef KI_CAS_TEST_HOOKS_H
#define KI_CAS_TEST_HOOKS_H

namespace KiCAS2 {

#ifndef NDEBUG
#define ASSERT(x) do{ if(!(x)) throw("KiCAS assertion failed"); } while (0)
#define DEBUG_ONLY(x)  x
#define NOEXCEPT_IN_RELEASE
#define CONSTEXPR_IN_RELEASE
#else
#define ASSERT(x)
#define DEBUG_ONLY(x)
#define NOEXCEPT_IN_RELEASE noexcept
#define CONSTEXPR_IN_RELEASE constexpr
#endif

#ifdef TEST_BUILD
/// Same as REQUIRE, but only count on failure
#define REQUIRE_NO_COUNT(x) \
    { const bool ok = x; if(!ok) REQUIRE(ok); }
#endif

}

#endif  // #ifndef KI_CAS_TEST_HOOKS_H
