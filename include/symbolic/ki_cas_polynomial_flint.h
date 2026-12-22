#ifndef KI_CAS_POLYNOMIAL_FLINT_H
#define KI_CAS_POLYNOMIAL_FLINT_H

#include "ki_cas_node_stack.h"
#include "ki_cas_node_template.h"

#include <utility>

namespace KiCAS2 {

namespace Node {

/// Attempt to cancel common polynomial factors between `num` and `den` via FLINT
/// `fmpq_mpoly_gcd_cofactors`.
/// Returns `{reduced_num, reduced_den}` if a non-trivial polynomial GCD was cancelled,
/// or `{nullptr, nullptr}` if coprime / not representable as multivariate polynomials.
std::pair<const Metadata*, const Metadata*> attemptPolynomialFractionReduction(
    const Metadata& num, const Metadata& den, NodeStack& stack, NodePool& pool);

/// Attempt to extract an exact `n`-th polynomial root of an `ADD` node via FLINT
/// (`fmpq_mpoly_sqrt` for `n == 2`, `fmpq_mpoly_factor` in general).
/// Returns `nullptr` if `node` is not an exact `n`-th polynomial power.
const Metadata* attemptPolynomialRoot(
    const Metadata& node, uint64_t n, NodeStack& stack, NodePool& pool);

/// Attempt to factor an `ADD` node via FLINT `fmpq_mpoly_factor` for logarithm expansion:
/// `ln(c * ∏ f_i^{e_i}) = ln(c) + ∑ e_i * ln(f_i)`.
/// Returns `nullptr` if `node` is irreducible with unit constant (no factoring occurred).
const Metadata* attemptPolynomialFactorForLn(
    const Metadata& node, NodeStack& stack, NodePool& pool);

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_POLYNOMIAL_FLINT_H
