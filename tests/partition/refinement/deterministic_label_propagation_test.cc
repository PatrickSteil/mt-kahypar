#include <thread>

#include "gmock/gmock.h"

#include "tests/definitions.h"
#include "mt-kahypar/definitions.h"
#include "mt-kahypar/partition/context.h"
#include "mt-kahypar/partition/metrics.h"
#include "mt-kahypar/partition/refinement/deterministic/deterministic_label_propagation.h"
#include "mt-kahypar/partition/refinement/gains/gain_definitions.h"
#include "mt-kahypar/utils/cast.h"

using ::testing::Test;

namespace mt_kahypar {

TEST(ADeterministicLabelPropagationRefiner, DoesNotMoveNodesIntoAnOverloadedBlockWithSeveralSourceBlocks) {
  using TypeTraits = StaticHypergraphTypeTraits;
  using Hypergraph = typename TypeTraits::Hypergraph;
  using PartitionedHypergraph = typename TypeTraits::PartitionedHypergraph;
  using Refiner = DeterministicLabelPropagationRefiner<GraphAndGainTypes<TypeTraits, Km1GainTypes>>;

  // The nodes 0 to 8 are in block 0 and are connected by a heavy hyperedge. The nodes 9, 10 and 11
  // are in the blocks 1, 2 and 3 and would improve the solution quality by moving to block 0.
  // The remaining nodes ensure that the blocks 1, 2 and 3 do not become empty.
  const HyperedgeWeight edge_weights[] = { 100, 1, 1, 1 };
  Hypergraph hypergraph = Hypergraph::Factory::construct(18, 4,
    { { 0, 1, 2, 3, 4, 5, 6, 7, 8 }, { 0, 9 }, { 1, 10 }, { 2, 11 } }, edge_weights);

  Context context;
  context.partition.k = 4;
  context.partition.preset_type = PresetType::deterministic;
  context.partition.instance_type = InstanceType::hypergraph;
  context.partition.partition_type = PartitionedHypergraph::TYPE;
  context.partition.objective = Objective::km1;
  context.partition.gain_policy = GainPolicy::km1;
  context.partition.enable_logging = false;
  context.partition.max_part_weights = { 3, 10, 10, 10 };
  context.partition.perfect_balance_part_weights = { 3, 10, 10, 10 };
  context.shared_memory.num_threads = std::thread::hardware_concurrency();
  context.shared_memory.static_balancing_work_packages = 32;
  context.refinement.label_propagation.maximum_iterations = 1;
  context.refinement.deterministic_refinement.num_sub_rounds_sync_lp = 1;
  context.refinement.deterministic_refinement.use_active_node_set = false;

  PartitionedHypergraph phg(context.partition.k, hypergraph, parallel_tag_t());
  const vec<PartitionID> partition = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 3, 1, 1, 2, 2, 3, 3 };
  for ( const HypernodeID& hn : phg.nodes() ) {
    phg.setOnlyNodePart(hn, partition[hn]);
  }
  phg.initializePartition();

  Refiner refiner(hypergraph.initialNumNodes(), hypergraph.initialNumEdges(), context);
  mt_kahypar_partitioned_hypergraph_t phg_ptr = utils::partitioned_hg_cast(phg);
  Metrics metrics;
  metrics.quality = metrics::quality(phg, context);
  metrics.imbalance = metrics::imbalance(phg, context);
  refiner.refine(phg_ptr, {}, metrics, 0.0);

  // Block 0 is already overloaded and must not become even heavier
  ASSERT_EQ(9, phg.partWeight(0));
}

}  // namespace mt_kahypar
