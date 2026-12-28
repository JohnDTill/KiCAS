#include "ki_cas_node_symbol.h"

#include "ki_cas_node_pool.h"
#include <cstring>

namespace KiCAS2 {

namespace Node {

const SymbolNode& Symbol::createSymbol(
        const std::string_view& str, NodePool& pool, size_t id) {
    char* raw = static_cast<char*>(pool.mem.allocate(sizeof(SymbolNode) + str.size(), alignof(SymbolNode)));
    char* str_dst = raw + sizeof(SymbolNode);
    if(!str.empty()) std::memcpy(str_dst, str.data(), str.size());
    const std::string_view owned_str(str_dst, str.size());
    const SymbolNode& node = *new (raw) SymbolNode(pool.claimNodeIndex(), owned_str, id);
    REGISTER_NODE(pool, node);

    return node;
}



}  // namespace Node

}  // namespace KiCAS2
