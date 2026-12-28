#ifndef KI_CAS_NODE_POOL_H
#define KI_CAS_NODE_POOL_H

#include "ki_cas_monotonic_arena.h"
#include "ki_cas_node_binary_decision_diagram_pool.h"
#include "ki_cas_node_matrix_pool.h"
#include "ki_cas_node_integers_pool.h"
#include "ki_cas_node_rationals_pool.h"
#include "ki_cas_node_unary_pool.h"
#include "ki_cas_node_binary_pool.h"
#include "ki_cas_node_nary_pool.h"
#include "ki_cas_node_scratch_space.h"
#include "ki_cas_test_hooks.h"

#include <limits>
#include <unordered_map>

#ifndef NDEBUG
#include <vector>
#endif

namespace KiCAS2 {

namespace Node {

DEBUG_ONLY(struct Metadata;)

/// Memory manager for dynamic node allocation and memoisation
struct NodePool {
    // Must be declared before managers so it is destroyed last (after mpz_clear/mpq_clear on nodes in mem)
    MonotonicArena mem;

    // General management
    uint32_t num_nodes =
        #include "ki_cas_constexpr_memoised_node_codegen_cnt_static_memoised.inc"
    ;

    // Scratch space
private:
    NodeScratchBuffer scratch_space;

public:
    // Specific encapsulated management
    NodePoolIntManager int_manager;
    NodePoolRationalManager rational_manager;
    NodePoolUnaryManager unary_manager;
    NodePoolBinaryManager binary_manager;
    NodePoolNaryManager nary_manager;
    NodePoolBinaryDecisionDiagramManager binary_decision_diagram_manager;
    NodePoolMatrixManager matrix_manager;

    explicit NodePool(size_t initial_buffer_size = 64 * 1024) NOEXCEPT_IN_RELEASE;
    NodePool(const NodePool&) = delete;
    NodePool& operator=(const NodePool&) = delete;

    #ifndef NDEBUG
    void registerNode(const Metadata& node);
    const Metadata& getNode(size_t index) noexcept;
    bool containsNode(const Metadata& node) noexcept;
    private: std::vector<const Metadata*> index_to_node;
    #endif

public:
    NodeScratchBuffer& scratchSpace() {
        scratch_space.ensureCapacity(num_nodes);
        return scratch_space;
    }

    uint32_t claimNodeIndex() NOEXCEPT_IN_RELEASE {
        ASSERT(num_nodes < std::numeric_limits<uint32_t>::max());
        return num_nodes++;
    }
};

#ifndef NDEBUG
#define REGISTER_NODE(pool, node) pool.registerNode(node)
#else
#define REGISTER_NODE(pool, node)
#endif

/// Import any node DAG from another NodePool into `dst_pool`, preserving
/// canonical memoisation and DAG/symbol sharing via `cache`.
/// Statically memoised nodes are returned in O(1).
const Metadata& importNode(
    const Metadata& node,
    NodePool& dst_pool,
    std::unordered_map<const Metadata*, const Metadata*>& cache);

/// Convenience overload for importing a single node DAG into `dst_pool`.
const Metadata& importNode(const Metadata& node, NodePool& dst_pool);

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_POOL_H
