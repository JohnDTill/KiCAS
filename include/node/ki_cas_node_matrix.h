#ifndef KI_CAS_NODE_MATRIX_H
#define KI_CAS_NODE_MATRIX_H

#include "ki_cas_node_template.h"
#include "ki_cas_test_hooks.h"

#include <cstring>
#include <span>

namespace KiCAS2 {

namespace Node {

/// Arena-allocated 2D dense symbolic matrix node (row-major).
struct MatrixNode {
    Metadata metadata;
    uint32_t rows;
    uint32_t cols;
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4200)
    const Metadata* data[];
#pragma warning(pop)
#elif defined(__GNUC__) || defined(__clang__)
    __extension__ const Metadata* data[];
#else
    const Metadata* data[];
#endif

    MatrixNode(uint32_t node_index, uint32_t rows, uint32_t cols, std::span<const Metadata* const> entries) NOEXCEPT_IN_RELEASE
        : metadata(Metadata(node_index, TypeMatrix)), rows(rows), cols(cols) {
        ASSERT(rows > 0 && cols > 0);
        ASSERT(entries.size() == static_cast<size_t>(rows) * cols);
        std::memcpy(data, entries.data(), entries.size() * sizeof(const Metadata*));
    }

    MatrixNode(const MatrixNode&) = delete;

    constexpr operator Metadata&() noexcept { return metadata; }
    constexpr operator const Metadata&() const noexcept { return metadata; }

    static MatrixNode& downcast(Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeMatrix);
        return reinterpret_cast<MatrixNode&>(metadata);
    }

    static const MatrixNode& downcast(const Metadata& metadata) NOEXCEPT_IN_RELEASE {
        ASSERT(metadata.type == TypeMatrix);
        return reinterpret_cast<const MatrixNode&>(metadata);
    }

    size_t size() const noexcept { return static_cast<size_t>(rows) * cols; }
    bool isSquare() const noexcept { return rows == cols; }

    std::span<const Metadata* const> entries() const noexcept {
        return std::span<const Metadata* const>(data, size());
    }

    const Metadata& at(uint32_t r, uint32_t c) const NOEXCEPT_IN_RELEASE {
        ASSERT(r < rows && c < cols);
        return *data[static_cast<size_t>(r) * cols + c];
    }
};
static_assert(std::is_standard_layout_v<MatrixNode>);

}  // namespace Node

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_MATRIX_H
