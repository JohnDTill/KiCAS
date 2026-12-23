#ifndef KI_CAS_NODE_MATRIX_POOL_H
#define KI_CAS_NODE_MATRIX_POOL_H

#include "ki_cas_node_matrix.h"
#include "ki_cas_node_set.h"

#include <cstring>
#include <span>

namespace KiCAS2 {

namespace Node {

struct MatrixNodeKey {
    uint32_t rows;
    uint32_t cols;
    std::span<const Metadata* const> entries;
};

struct MatrixNodeHash {
    static size_t hashData(uint32_t rows, uint32_t cols, std::span<const Metadata* const> entries) noexcept {
        size_t h = hashU64((static_cast<uint64_t>(rows) << 32) | cols);
        for(const Metadata* e : entries)
            h = (h * 0x9e3779b9U) ^ hashPtr(e);
        return h;
    }

    size_t operator()(const MatrixNodeKey& k) const noexcept {
        return hashData(k.rows, k.cols, k.entries);
    }

    size_t operator()(const MatrixNode* n) const noexcept {
        return hashData(n->rows, n->cols, n->entries());
    }
};

struct MatrixNodeEqual {
    bool operator()(const MatrixNode* n, const MatrixNodeKey& k) const noexcept {
        return n->rows == k.rows
            && n->cols == k.cols
            && std::memcmp(n->data, k.entries.data(), n->size() * sizeof(const Metadata*)) == 0;
    }

    bool operator()(const MatrixNode* a, const MatrixNode* b) const noexcept {
        return a == b;
    }
};

struct NodePoolMatrixManager {
    NodeSet<MatrixNode, MatrixNodeHash, MatrixNodeEqual, /*CacheHash=*/true> memoised;
};

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_MATRIX_POOL_H
