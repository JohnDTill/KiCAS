#include "ki_cas_node_symbol.h"

#include "ki_cas_node_pool.h"

namespace KiCAS2 {

namespace Node {

const SymbolNode& Symbol::createSymbol(
        const std::string_view& str, NodePool& pool, size_t id) {
    void* ptr = pool.mem.allocate(sizeof(SymbolNode), alignof(SymbolNode));
    const SymbolNode& node = *new (ptr) SymbolNode(pool.claimNodeIndex(), str, id);
    REGISTER_NODE(pool, node);

    return node;
}



}  // namespace Node

}  // namespace KiCAS2
