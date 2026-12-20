#ifndef KI_CAS_NODE_TEMPLATE_H
#define KI_CAS_NODE_TEMPLATE_H

#include <stddef.h>
#include <stdint.h>
#include <type_traits>

namespace KiCAS2 {

namespace Node {

struct NodePool;  // Forward declaration of memory management struct

/// Tag marking what the node stores
enum Type : uint32_t {
    #include "ki_cas_constexpr_memoised_node_codegen_constants_types.inc"
    TypeSymbol,
    TypeZero,
    TypeIntNativePos,
    TypeIntNativeNeg,
    TypeIntBig,
    TypeRatNativePos,
    TypeRatNativeNeg,
    TypeRatBig,
    TypeFloat,
    TypeBinaryDecisionDiagram,
    #include "ki_cas_constexpr_memoised_node_codegen_unary_types.inc"
    #include "ki_cas_constexpr_memoised_node_codegen_binary_types.inc"
    #include "ki_cas_constexpr_memoised_node_codegen_nary_types.inc"
};

/// Data which is common to all nodes
struct Metadata {
    uint32_t index;  /// Node numbering scheme which is unique for an instance
    Type type;  /// Tag marking what the node stores

    constexpr Metadata(uint32_t index, Type type) noexcept
        : index(index), type(type) {}

    constexpr bool operator==(const Metadata& node) const noexcept {
        return this == &node;
    }
};

#ifndef NDEBUG
inline constexpr bool isUnary(Type type) noexcept {
    switch(type){
        #include "ki_cas_constexpr_memoised_node_codegen_unary_cases.inc"
    default:
        return false;
    }
}

inline constexpr bool isUnary(const Metadata& metadata) noexcept {
    return isUnary(metadata.type);
}

inline constexpr bool isBinary(Type type) noexcept {
    switch(type){
        #include "ki_cas_constexpr_memoised_node_codegen_binary_cases.inc"
    default:
        return false;
    }
}

inline constexpr bool isBinary(const Metadata& metadata) noexcept {
    return isBinary(metadata.type);
}

inline constexpr bool isBinaryUnordered(Type type) noexcept {
    switch(type){
        #include "ki_cas_constexpr_memoised_node_codegen_binary_cases_commutative.inc"
    default:
        return false;
    }
}

inline constexpr bool isBinaryUnordered(const Metadata& metadata) noexcept {
    return isBinaryUnordered(metadata.type);
}

inline constexpr bool isBinaryOrdered(Type type) noexcept {
    switch(type){
        #include "ki_cas_constexpr_memoised_node_codegen_binary_cases_noncommutative.inc"
    default:
        return false;
    }
}

inline constexpr bool isBinaryOrdered(const Metadata& metadata) noexcept {
    return isBinaryOrdered(metadata.type);
}

inline constexpr bool isNary(Type type) noexcept {
    switch(type){
        #include "ki_cas_constexpr_memoised_node_codegen_nary_cases.inc"
    default:
        return false;
    }
}

inline constexpr bool isNary(const Metadata& metadata) noexcept {
    return isNary(metadata.type);
}

inline constexpr bool isNaryUnordered(Type type) noexcept {
    switch(type){
        #include "ki_cas_constexpr_memoised_node_codegen_nary_cases_commutative.inc"
    default:
        return false;
    }
}

inline constexpr bool isNaryUnordered(const Metadata& metadata) noexcept {
    return isNaryUnordered(metadata.type);
}

inline constexpr bool isNaryOrdered(Type type) noexcept {
    switch(type){
        #include "ki_cas_constexpr_memoised_node_codegen_nary_cases_noncommutative.inc"
    default:
        return false;
    }
}

inline constexpr bool isNaryOrdered(const Metadata& metadata) noexcept {
    return isNaryOrdered(metadata.type);
}
#endif

#include "ki_cas_constexpr_memoised_node_codegen_constants_decl.inc"

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_TEMPLATE_H
