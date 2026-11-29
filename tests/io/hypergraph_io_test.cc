/*******************************************************************************
 * MIT License
 *
 * This file is part of Mt-KaHyPar.
 *
 * Copyright (C) 2019 Tobias Heuer <tobias.heuer@kit.edu>
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 ******************************************************************************/

#include <fstream>

#include <filesystem>

#include "gmock/gmock.h"

#include "tests/definitions.h"
#include "mt-kahypar/io/hypergraph_io.h"
#include "mt-kahypar/io/io_utils.h"
#include "mt-kahypar/io/hypergraph_factory.h"
#include "mt-kahypar/partition/context_enum_classes.h"

using ::testing::Test;

namespace mt_kahypar {
namespace io {

template<typename Hypergraph>
class AnInputReader : public Test {

 public:
  AnInputReader() :
    hypergraph() { }

  void readHypergraph(const std::string& filename, const FileFormat format) {
    hypergraph = readInputFile<Hypergraph>(filename, format, true, true, true);
  }

  void verifyIncidentNets(const std::vector< std::set<HyperedgeID> >& references) {
    ASSERT(hypergraph.initialNumNodes() == references.size());
    for (HypernodeID hn = 0; hn < hypergraph.initialNumNodes(); ++hn) {
      const std::set<HyperedgeID>& reference = references[hn];
      size_t count = 0;
      for (const HyperedgeID& he : hypergraph.incidentEdges(hn)) {
        ASSERT_TRUE(reference.find(he) != reference.end()) << V(hn) << V(he);
        count++;
      }
      ASSERT_EQ(count, reference.size());
    }
  }


  void verifyPins(const std::vector< std::set<HypernodeID> >& references) {
    ASSERT(hypergraph.initialNumEdges() == references.size());
    for (HyperedgeID he = 0; he < hypergraph.initialNumEdges(); ++he) {
      const std::set<HypernodeID>& reference = references[he];
      size_t count = 0;
      for (const HypernodeID& pin : hypergraph.pins(he)) {
        ASSERT_TRUE(reference.find(pin) != reference.end()) << V(he) << " " << V(pin);
        count++;
      }
      ASSERT_EQ(count, reference.size());
    }
  }

  void verifyNeighbors(const std::vector<std::set<HypernodeID>> references) {
    ASSERT(hypergraph.initialNumNodes() == references.size());
    for ( const HypernodeID& hn : hypergraph.nodes() ) {
      size_t cnt = 0;
      const std::set<HypernodeID>& reference = references[hn];
      for ( const HyperedgeID& he : hypergraph.incidentEdges(hn) ) {
        ASSERT_EQ(hypergraph.edgeSize(he), 2);
        for ( const HypernodeID& pin : hypergraph.pins(he) ) {
          if ( pin != hn ) {
            ASSERT_TRUE(reference.find(pin) != reference.end()) << V(he) << " " << V(pin);
            ++cnt;
          }
        }
      }
      ASSERT_EQ(cnt, reference.size()) << V(hn);
    }
  }

  void verifyNeighborsAndEdgeWeights(const std::vector<std::set<std::pair<HypernodeID,HyperedgeWeight>>> references) {
    ASSERT(hypergraph.initialNumNodes() == references.size());
    for ( const HypernodeID& hn : hypergraph.nodes() ) {
      size_t cnt = 0;
      const std::set<std::pair<HypernodeID,HyperedgeWeight>>& reference = references[hn];
      for ( const HyperedgeID& he : hypergraph.incidentEdges(hn) ) {
        ASSERT_EQ(hypergraph.edgeSize(he), 2);
        const HyperedgeWeight w = hypergraph.edgeWeight(he);
        for ( const HypernodeID& target : hypergraph.pins(he) ) {
          if ( target != hn ) {
            ASSERT_TRUE(reference.find({target, w}) != reference.end()) << V(he) << V(hn) << V(target) << V(w);
            ++cnt;
          }
        }
      }
      ASSERT_EQ(cnt, reference.size()) << V(hn);
    }
  }

  void verifyParsingException(const std::string& file, FileFormat format) {
    std::ifstream check_file(file);
    ALWAYS_ASSERT(static_cast<bool>(check_file), "file does not exist:" << file);
    ASSERT_THROW(this->readHypergraph(file, format), InvalidInputException);
  }

  Hypergraph hypergraph;
};

template<typename Hypergraph>
using AHypergraphReader = AnInputReader<Hypergraph>;
TYPED_TEST_SUITE(AHypergraphReader, tests::HypergraphTestTypes);

template<typename Graph>
using AGraphReader = AnInputReader<Graph>;
TYPED_TEST_SUITE(AGraphReader, tests::GraphAndHypergraphTestTypes);

TYPED_TEST(AHypergraphReader, ReadsAnUnweightedHypergraph) {
  this->readHypergraph(TEST_FILE("instances/unweighted_hypergraph.hgr"), FileFormat::hMetis);

  // Verify Incident Nets
  this->verifyIncidentNets(
    { { 0, 1 }, { 1 }, { 0, 3 }, { 1, 2 },
      {1, 2}, { 3 }, { 2, 3 } });

  // Verify Pins
  this->verifyPins({ { 0, 2 }, { 0, 1, 3, 4 },
    { 3, 4, 6 }, { 2, 5, 6 } });

  // Verify Node Weights
  ASSERT_EQ(1, this->hypergraph.nodeWeight(0));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(1));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(2));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(3));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(4));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(5));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(6));

  // Verify Edge Weights
  ASSERT_EQ(1, this->hypergraph.edgeWeight(0));
  ASSERT_EQ(1, this->hypergraph.edgeWeight(1));
  ASSERT_EQ(1, this->hypergraph.edgeWeight(2));
  ASSERT_EQ(1, this->hypergraph.edgeWeight(3));
}

TYPED_TEST(AHypergraphReader, ReadsAnUnweightedHypergraphWithDuplicatedPins) {
  this->readHypergraph(TEST_FILE("instances/unweighted_hypergraph_duplicated_pins.hgr"), FileFormat::hMetis);

  // Verify Incident Nets
  this->verifyIncidentNets(
    { { 0, 1 }, { 1 }, { 0, 3 }, { 1, 2 },
      {1, 2}, { 3 }, { 2, 3 } });

  // Verify Pins
  this->verifyPins({ { 0, 2 }, { 0, 1, 3, 4 },
    { 3, 4, 6 }, { 2, 5, 6 } });
}

TYPED_TEST(AHypergraphReader, ReadsAnHypergraphWithEdgeWeightsAndSinglePin) {
  this->readHypergraph(TEST_FILE("instances/hypergraph_with_edge_weights_single_pin.hgr"), FileFormat::hMetis);

  // Verify Incident Nets
  this->verifyIncidentNets(
    { { 0 }, { 0 }, { 2 }, { 0, 1 },
      {0, 1}, { 2 }, { 1, 2 } });

  // Verify Pins
  this->verifyPins({ { 0, 1, 3, 4 }, { 3, 4, 6 }, { 2, 5, 6 } });

  // Verify Node Weights
  ASSERT_EQ(1, this->hypergraph.nodeWeight(0));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(1));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(2));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(3));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(4));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(5));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(6));

  // Verify Edge Weights
  ASSERT_EQ(2, this->hypergraph.edgeWeight(0));
  ASSERT_EQ(3, this->hypergraph.edgeWeight(1));
  ASSERT_EQ(8, this->hypergraph.edgeWeight(2));
}

TYPED_TEST(AHypergraphReader, ReadsAnHypergraphWithEdgeWeights) {
  this->readHypergraph(TEST_FILE("instances/hypergraph_with_edge_weights.hgr"), FileFormat::hMetis);

  // Verify Incident Nets
  this->verifyIncidentNets(
    { { 0, 1 }, { 1 }, { 0, 3 }, { 1, 2 },
      {1, 2}, { 3 }, { 2, 3 } });

  // Verify Pins
  this->verifyPins({ { 0, 2 }, { 0, 1, 3, 4 },
    { 3, 4, 6 }, { 2, 5, 6 } });

  // Verify Node Weights
  ASSERT_EQ(1, this->hypergraph.nodeWeight(0));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(1));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(2));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(3));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(4));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(5));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(6));

  // Verify Edge Weights
  ASSERT_EQ(4, this->hypergraph.edgeWeight(0));
  ASSERT_EQ(2, this->hypergraph.edgeWeight(1));
  ASSERT_EQ(3, this->hypergraph.edgeWeight(2));
  ASSERT_EQ(8, this->hypergraph.edgeWeight(3));
}

TYPED_TEST(AHypergraphReader, ReadsAnHypergraphWithNodeWeights) {
  this->readHypergraph(TEST_FILE("instances/hypergraph_with_node_weights.hgr"), FileFormat::hMetis);

  // Verify Incident Nets
  this->verifyIncidentNets(
    { { 0, 1 }, { 1 }, { 0, 3 }, { 1, 2 },
      {1, 2}, { 3 }, { 2, 3 } });

  // Verify Pins
  this->verifyPins({ { 0, 2 }, { 0, 1, 3, 4 },
    { 3, 4, 6 }, { 2, 5, 6 } });

  // Verify Node Weights
  ASSERT_EQ(5, this->hypergraph.nodeWeight(0));
  ASSERT_EQ(8, this->hypergraph.nodeWeight(1));
  ASSERT_EQ(2, this->hypergraph.nodeWeight(2));
  ASSERT_EQ(3, this->hypergraph.nodeWeight(3));
  ASSERT_EQ(4, this->hypergraph.nodeWeight(4));
  ASSERT_EQ(9, this->hypergraph.nodeWeight(5));
  ASSERT_EQ(8, this->hypergraph.nodeWeight(6));

  // Verify Edge Weights
  ASSERT_EQ(1, this->hypergraph.edgeWeight(0));
  ASSERT_EQ(1, this->hypergraph.edgeWeight(1));
  ASSERT_EQ(1, this->hypergraph.edgeWeight(2));
  ASSERT_EQ(1, this->hypergraph.edgeWeight(3));
}

TYPED_TEST(AHypergraphReader, ReadsAnHypergraphWithNodeAndEdgeWeights) {
  this->readHypergraph(TEST_FILE("instances/hypergraph_with_node_and_edge_weights.hgr"), FileFormat::hMetis);

  // Verify Incident Nets
  this->verifyIncidentNets(
    { { 0, 1 }, { 1 }, { 0, 3 }, { 1, 2 },
      {1, 2}, { 3 }, { 2, 3 } });

  // Verify Pins
  this->verifyPins({ { 0, 2 }, { 0, 1, 3, 4 },
    { 3, 4, 6 }, { 2, 5, 6 } });

  // Verify Node Weights
  ASSERT_EQ(5, this->hypergraph.nodeWeight(0));
  ASSERT_EQ(8, this->hypergraph.nodeWeight(1));
  ASSERT_EQ(2, this->hypergraph.nodeWeight(2));
  ASSERT_EQ(3, this->hypergraph.nodeWeight(3));
  ASSERT_EQ(4, this->hypergraph.nodeWeight(4));
  ASSERT_EQ(9, this->hypergraph.nodeWeight(5));
  ASSERT_EQ(8, this->hypergraph.nodeWeight(6));

  // Verify Edge Weights
  ASSERT_EQ(4, this->hypergraph.edgeWeight(0));
  ASSERT_EQ(2, this->hypergraph.edgeWeight(1));
  ASSERT_EQ(3, this->hypergraph.edgeWeight(2));
  ASSERT_EQ(8, this->hypergraph.edgeWeight(3));
}

TYPED_TEST(AHypergraphReader, HypergraphIdOverflow) {
  this->verifyParsingException(TEST_FILE("instances/hypergraph_id_overflow.hgr"), FileFormat::hMetis);
}

TYPED_TEST(AHypergraphReader, HypergraphTooFewNodeWeights) {
  this->verifyParsingException(TEST_FILE("instances/hypergraph_with_too_few_node_weights.hgr"), FileFormat::hMetis);
}

TYPED_TEST(AGraphReader, ReadsAMetisGraph) {
  this->readHypergraph(TEST_FILE("instances/unweighted_graph.graph"), FileFormat::Metis);

  // Verify Neighbors
  this->verifyNeighbors(
    { { 1, 2, 4 },
      { 0, 2, 3 },
      { 0, 1, 3, 4 },
      { 1, 2, 5, 6 },
      { 0, 2, 5 },
      { 3, 4, 6 },
      { 3, 5 },
      { } } );

  // Verify Node Weights
  ASSERT_EQ(1, this->hypergraph.nodeWeight(0));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(1));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(2));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(3));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(4));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(5));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(6));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(7));

  // Verify Edge Weights
  for ( HyperedgeID e : {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10} ) {
    ASSERT_EQ(1, this->hypergraph.edgeWeight(e));
  }
}

TYPED_TEST(AGraphReader, ReadsAMetisGraphWithNodeWeights) {
  this->readHypergraph(TEST_FILE("instances/graph_with_node_weights.graph"), FileFormat::Metis);

  // Verify Neighbors
  this->verifyNeighbors(
    { { 1, 2, 4 },
      { 0, 2, 3 },
      { 0, 1, 3, 4 },
      { 1, 2, 5, 6 },
      { 0, 2, 5 },
      { 3, 4, 6 },
      { 3, 5 },
      { } } );

  // Verify Node Weights
  ASSERT_EQ(4, this->hypergraph.nodeWeight(0));
  ASSERT_EQ(2, this->hypergraph.nodeWeight(1));
  ASSERT_EQ(5, this->hypergraph.nodeWeight(2));
  ASSERT_EQ(3, this->hypergraph.nodeWeight(3));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(4));
  ASSERT_EQ(6, this->hypergraph.nodeWeight(5));
  ASSERT_EQ(2, this->hypergraph.nodeWeight(6));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(7));

  // Verify Edge Weights
  for ( HyperedgeID e : {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10} ) {
    ASSERT_EQ(1, this->hypergraph.edgeWeight(e));
  }
}

TYPED_TEST(AGraphReader, ReadsAMetisGraphWithEdgeWeights) {
  this->readHypergraph(TEST_FILE("instances/graph_with_edge_weights.graph"), FileFormat::Metis);

  // Verify Neighbors and Edge Weights
  this->verifyNeighborsAndEdgeWeights(
    { { { 1, 1 }, { 2, 2 }, { 4, 1 } },
      { { 0, 1 }, { 2, 2 }, { 3, 1 } },
      { { 0, 2 }, { 1, 2 }, { 3, 2 }, { 4, 3 } },
      { { 1, 1 }, { 2, 2 }, { 5, 2 }, { 6, 5 } },
      { { 0, 1 }, { 2, 3 }, { 5, 2 } },
      { { 3, 2 }, { 4, 2 }, { 6, 6 } },
      { { 3, 5 }, { 5, 6 } },
      { } } );

  // Verify Node Weights
  ASSERT_EQ(1, this->hypergraph.nodeWeight(0));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(1));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(2));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(3));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(4));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(5));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(6));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(7));
}

TYPED_TEST(AGraphReader, ReadsAMetisGraphWithNodeAndEdgeWeights) {
  this->readHypergraph(TEST_FILE("instances/graph_with_node_and_edge_weights.graph"), FileFormat::Metis);

  // Verify Neighbors and Edge Weights
  this->verifyNeighborsAndEdgeWeights(
    { { { 1, 1 }, { 2, 2 }, { 4, 1 } },
      { { 0, 1 }, { 2, 2 }, { 3, 1 } },
      { { 0, 2 }, { 1, 2 }, { 3, 2 }, { 4, 3 } },
      { { 1, 1 }, { 2, 2 }, { 5, 2 }, { 6, 5 } },
      { { 0, 1 }, { 2, 3 }, { 5, 2 } },
      { { 3, 2 }, { 4, 2 }, { 6, 6 } },
      { { 3, 5 }, { 5, 6 } },
      { } } );

  // Verify Node Weights
  ASSERT_EQ(4, this->hypergraph.nodeWeight(0));
  ASSERT_EQ(2, this->hypergraph.nodeWeight(1));
  ASSERT_EQ(5, this->hypergraph.nodeWeight(2));
  ASSERT_EQ(3, this->hypergraph.nodeWeight(3));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(4));
  ASSERT_EQ(6, this->hypergraph.nodeWeight(5));
  ASSERT_EQ(2, this->hypergraph.nodeWeight(6));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(7));
}

TYPED_TEST(AGraphReader, MetisGraphWithMissingNewline) {
  this->readHypergraph(TEST_FILE("instances/graph_no_newline.graph"), FileFormat::Metis);

  // Verify Neighbors
  this->verifyNeighbors(
    { { 1, 2, 4 },
      { 0, 2, 3 },
      { 0, 1, 3, 4 },
      { 1, 2, 5, 6 },
      { 0, 2, 5 },
      { 3, 4, 6 },
      { 3, 5 } } );

  // Verify Node Weights
  ASSERT_EQ(1, this->hypergraph.nodeWeight(0));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(1));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(2));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(3));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(4));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(5));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(6));

  // Verify Edge Weights
  for ( HyperedgeID e : {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10} ) {
    ASSERT_EQ(1, this->hypergraph.edgeWeight(e));
  }
}

TYPED_TEST(AGraphReader, MetisGraphWithMissingNewlineWindow) {
  this->readHypergraph(TEST_FILE("instances/graph_no_newline_windows.graph"), FileFormat::Metis);

  // Verify Neighbors
  this->verifyNeighbors(
    { { 1, 2, 4 },
      { 0, 2, 3 },
      { 0, 1, 3, 4 },
      { 1, 2, 5, 6 },
      { 0, 2, 5 },
      { 3, 4, 6 },
      { 3, 5 } } );

  // Verify Node Weights
  ASSERT_EQ(1, this->hypergraph.nodeWeight(0));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(1));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(2));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(3));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(4));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(5));
  ASSERT_EQ(1, this->hypergraph.nodeWeight(6));

  // Verify Edge Weights
  for ( HyperedgeID e : {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10} ) {
    ASSERT_EQ(1, this->hypergraph.edgeWeight(e));
  }
}

TYPED_TEST(AGraphReader, MetisGraphEmptyLines) {
  this->readHypergraph(TEST_FILE("instances/graph_empty_lines.graph"), FileFormat::Metis);

  // Verify Neighbors
  this->verifyNeighbors(
    { { 1, 2 }, { 0, 2 }, { 0, 1 },
      { }, { }, { },
      { }, { }, { },
      { }, { }, { },
      { }, { }, { } } );
}

TYPED_TEST(AGraphReader, MetisTooFewLines) {
  this->verifyParsingException(TEST_FILE("instances/graph_too_few_lines.graph"), FileFormat::Metis);
}

TYPED_TEST(AGraphReader, MetisTooFewLinesWindows) {
  this->verifyParsingException(TEST_FILE("instances/graph_too_few_lines_windows.graph"), FileFormat::Metis);
}

TYPED_TEST(AGraphReader, MetisOneLineTooFew) {
  this->verifyParsingException(TEST_FILE("instances/graph_one_line_too_few.graph"), FileFormat::Metis);
}

TYPED_TEST(AGraphReader, MetisOneEdgeTooMany) {
  this->verifyParsingException(TEST_FILE("instances/graph_too_many_edges.graph"), FileFormat::Metis);
}

TYPED_TEST(AGraphReader, MetisOneEdgeTooFew) {
  this->verifyParsingException(TEST_FILE("instances/graph_too_few_edges.graph"), FileFormat::Metis);
}

TYPED_TEST(AGraphReader, MetisIdOverflow) {
  this->verifyParsingException(TEST_FILE("instances/graph_id_overflow.graph"), FileFormat::Metis);
}

namespace {

std::string writeTemporaryFile(const std::string& name, const std::string& content) {
  const std::string path = (std::filesystem::temp_directory_path() / name).string();
  std::ofstream(path, std::ios::binary) << content;
  return path;
}

}  // namespace

#ifdef MAP_FIXED_NOREPLACE
// The parser looks at the byte after the end of the file. If the file size is a multiple
// of the page size, the file mapping itself does not provide this byte.
TEST(AFileMapping, IsFollowedByAReadableZeroByteIfFileSizeIsMultipleOfPageSize) {
  const size_t page_size = sysconf(_SC_PAGESIZE);
  const std::string path = writeTemporaryFile("mtkahypar_page_sized_file", std::string(page_size, '1'));
  FileHandle handle = mmap_file(path);

  // The page after the file must already be in use by the mapping
  void* next_page = mmap(handle.mapped_file + page_size, page_size, PROT_NONE,
    MAP_PRIVATE | MAP_ANONYMOUS | MAP_FIXED_NOREPLACE, -1, 0);
  if ( next_page != MAP_FAILED ) {
    munmap(next_page, page_size);
    ADD_FAILURE() << "The page after the file is not part of the mapping";
  } else {
    ASSERT_EQ('\0', handle.mapped_file[handle.length]);
  }

  munmap_file(handle);
  std::filesystem::remove(path);
}
#endif

TEST(AFileMapping, ReportsFilesThatCannotBeOpenedAsInvalidInput) {
  const std::string path = writeTemporaryFile("mtkahypar_unreadable_file", "1 2\n1 2\n");
  std::filesystem::permissions(path, std::filesystem::perms::none);
  if ( !std::ifstream(path).good() ) {  // the permissions have no effect for the root user
    ASSERT_THROW(mmap_file(path), InvalidInputException);
  }
  std::filesystem::remove(path);
}

#ifdef __linux__
TEST(AFileMapping, IsReleasedIfParsingFails) {
  for ( const bool is_graph : { false, true } ) {
    const std::string name = "mtkahypar_invalid_input_for_mapping";
    const std::string path = writeTemporaryFile(name, "1 2\nx y\n\n");
    ASSERT_THROW(readInputFile<ds::StaticHypergraph>(
      path, is_graph ? FileFormat::Metis : FileFormat::hMetis, true, true, true), InvalidInputException);

    std::ifstream maps("/proc/self/maps");
    for ( std::string line; std::getline(maps, line); ) {
      ASSERT_EQ(std::string::npos, line.find(name)) << line;
    }
    std::filesystem::remove(path);
  }
}
#endif

TEST(AMetisReader, RejectsAsymmetricGraphs) {
  const std::vector<std::string> contents = {
    "3 2\n2 3\n1\n2\n",             // edge {1,3} is only listed for node 1, but {2,3} only for node 3
    "2 1\n2\n\n",                    // the backward edge is missing
    "3 1\n2\n1\n1\n" };             // additional backward edge
  for ( const std::string& content : contents ) {
    const std::string path = writeTemporaryFile("mtkahypar_asymmetric.graph", content);
    ASSERT_THROW(readInputFile<ds::StaticHypergraph>(path, FileFormat::Metis, true, true, true),
                 InvalidInputException) << content;
    std::filesystem::remove(path);
  }
}

TEST(AMetisReader, WarnsAboutDifferentWeightsAndUsesTheWeightOfTheSmallerEndpoint) {
  for ( const bool is_symmetric : { true, false } ) {
    const std::string path = writeTemporaryFile("mtkahypar_asymmetric_weights.graph",
      is_symmetric ? "2 1 1\n2 5\n1 5\n" : "2 1 1\n2 5\n1 6\n");
    ::testing::internal::CaptureStdout();
    ::testing::internal::CaptureStderr();
    ds::StaticHypergraph hypergraph =
      readInputFile<ds::StaticHypergraph>(path, FileFormat::Metis, true, true, true);
    const std::string output = ::testing::internal::GetCapturedStdout() + ::testing::internal::GetCapturedStderr();
    ASSERT_EQ(5, hypergraph.edgeWeight(0));
    ASSERT_EQ(is_symmetric, output.find("different weights") == std::string::npos) << output;
    std::filesystem::remove(path);
  }
}

TEST(AMetisReader, ReadsSymmetricGraphsWithUnsortedNeighborsAndDuplicatedEdges) {
  const std::string path = writeTemporaryFile("mtkahypar_symmetric.graph",
    "3 3 1\n3 7 2 5 2 4\n1 4 1 5\n1 7\n");
  ds::StaticHypergraph hypergraph =
    readInputFile<ds::StaticHypergraph>(path, FileFormat::Metis, true, true, true);
  ASSERT_EQ(3, hypergraph.initialNumNodes());
  ASSERT_EQ(3, hypergraph.initialNumEdges());
  std::filesystem::remove(path);
}

TEST(APartitionFileReader, ReadsAFileWithTrailingWhitespace) {
  const std::string path = writeTemporaryFile("mtkahypar_partition_whitespace", "0\n1\n1 \n\n");
  std::vector<PartitionID> partition;
  readPartitionFile(path, 3, partition);
  ASSERT_EQ((std::vector<PartitionID>{ 0, 1, 1 }), partition);
  std::filesystem::remove(path);
}

TEST(APartitionFileReader, RejectsInvalidContent) {
  for ( const std::string content : { "0\n1\n1\nabc\n", "0\n1\n1.5\n", "0\n1\n1\n99999999999\n", "0\nx\n1\n" } ) {
    const std::string path = writeTemporaryFile("mtkahypar_partition_invalid", content);
    std::vector<PartitionID> partition;
    ASSERT_THROW(readPartitionFile(path, 3, partition), InvalidInputException) << content;
    std::filesystem::remove(path);
  }
}

}  // namespace io
}  // namespace mt_kahypar
