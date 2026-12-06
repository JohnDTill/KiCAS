#ifndef KI_CAS_NODE_PRINTER_H
#define KI_CAS_NODE_PRINTER_H

#include "ki_cas_node_template.h"

#include <string>

namespace KiCAS2 {

void appendStringTypeset(std::string& out, const Node::Metadata& node);

}  // namespace KiCAS2

#endif  // #ifndef KI_CAS_NODE_PRINTER_H
