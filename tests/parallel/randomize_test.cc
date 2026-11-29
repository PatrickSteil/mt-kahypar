/*******************************************************************************
 * MIT License
 *
 * This file is part of Mt-KaHyPar.
 *
 * Copyright (C) 2026 Patrick Steil
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 ******************************************************************************/

#include "gmock/gmock.h"

#include <tbb/task_arena.h>

#include "mt-kahypar/parallel/thread_management.h"
#include "mt-kahypar/utils/randomize.h"

using ::testing::Test;

namespace mt_kahypar {

// The number of thread IDs can grow after the Randomize singleton has been created,
// e.g., if the thread pool is terminated and initialized again with more threads.
TEST(ARandomize, SeedsAllGeneratorsIfNumberOfThreadIdsGrows) {
#if defined(KAHYPAR_ENABLE_THREAD_PINNING) && !defined(MT_KAHYPAR_LIBRARY_MODE)
  GTEST_SKIP() << "With thread pinning, thread IDs are CPU IDs and their number is constant";
#endif
  utils::Randomize& rand = utils::Randomize::instance();
  const int larger_concurrency = 4 * static_cast<int>(parallel::max_num_thread_ids());

  tbb::task_arena larger_arena(larger_concurrency);
  larger_arena.execute([&] {
    ASSERT_EQ(static_cast<size_t>(larger_concurrency), parallel::max_num_thread_ids());
    // generator i is seeded with seed + i
    const int last_id = larger_concurrency - 1;
    rand.setSeed(42);
    const int actual = rand.getRandomInt(0, 1000000, last_id);
    rand.setSeed(42 + last_id);
    ASSERT_EQ(rand.getRandomInt(0, 1000000, 0), actual);
  });
}

}  // namespace mt_kahypar
