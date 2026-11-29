#pragma once

#include <string>
#include <vector>

#include "mt-kahypar/macros.h"
#include "mt-kahypar/datastructures/hypergraph_common.h"
#include "mt-kahypar/io/hypergraph_io.h"
#include "mt-kahypar/utils/exception.h"

namespace mt_kahypar {

// ! Reads a partition file with one block ID per node and terminates with an error message
// ! if the file is invalid, i.e., if not every node is assigned to a block in [0, k).
inline std::vector<PartitionID> readCheckedPartitionFile(const std::string& filename,
                                                         const HypernodeID num_nodes,
                                                         const PartitionID k) {
  std::vector<PartitionID> partition;
  try {
    io::readPartitionFile(filename, num_nodes, partition);
  } catch ( const InvalidInputException& e ) {
    ERR(e.what());
  }
  for ( HypernodeID hn = 0; hn < num_nodes; ++hn ) {
    if ( partition[hn] < 0 || partition[hn] >= k ) {
      ERR("Invalid partition file: node" << (hn + 1) << "is assigned to block" << partition[hn]
          << ", but block IDs must be between 0 and" << (k - 1));
    }
  }
  return partition;
}

}  // namespace mt_kahypar
