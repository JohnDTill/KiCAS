#include "ki_cas_node_floats.h"

#include "ki_cas_node_pool.h"

namespace KiCAS2 {

namespace Node {

const FloatNode& Float::createFloat(FloatingPoint val, NodePool& pool) {
    void* ptr = pool.mem.allocate(sizeof(FloatNode), alignof(FloatNode));
    const FloatNode& node = *new (ptr) FloatNode(pool.claimNodeIndex(), val);
    REGISTER_NODE(pool, node);

    return node;
}

const Metadata& Float::memoiseFloat(FloatingPoint val, NodePool& pool) {
    // No point in memoising floats, just allocate
    return createFloat(val, pool);
}

const Metadata& Float::memoiseFloatNodeWithCopy(const FloatNode& node, NodePool& pool) {
    // No point in memoising floats, just allocate
    return createFloat(node.payload, pool);
}

const Metadata& Float::memoiseFloatNodeFromSamePoolWithOwnership(const FloatNode& node, NodePool& pool) {
    ASSERT(pool.containsNode(node));

    // No point in memoising floats
    return node;
}

}  // namespace Node

}  // namespace KiCAS2
