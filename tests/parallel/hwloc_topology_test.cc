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

#if !defined(KAHYPAR_DISABLE_HWLOC) && defined(__linux__)

#include <sched.h>
#include <sys/wait.h>
#include <unistd.h>

#include "mt-kahypar/parallel/hwloc_topology.h"

using ::testing::Test;

namespace mt_kahypar {
namespace parallel {

TEST(AHwlocTopology, IsRestrictedToTheCpusTheProcessIsBoundTo) {
  cpu_set_t available;
  ASSERT_EQ(0, sched_getaffinity(0, sizeof(available), &available));
  // note: the calling thread might already be pinned to a single CPU (thread pinning)
  if ( sysconf(_SC_NPROCESSORS_ONLN) < 2 ) {
    GTEST_SKIP() << "Requires at least two CPUs";
  }
  int cpu = 0;
  while ( !CPU_ISSET(cpu, &available) ) ++cpu;

  // hwloc considers the binding of the whole process. We therefore bind a forked
  // child, which does not contain any of the worker threads of the test binary.
  const pid_t pid = fork();
  ASSERT_NE(-1, pid);
  if ( pid == 0 ) {
    cpu_set_t single_cpu;
    CPU_ZERO(&single_cpu);
    CPU_SET(cpu, &single_cpu);
    if ( sched_setaffinity(0, sizeof(single_cpu), &single_cpu) != 0 ) {
      _exit(255);
    }
    hwloc_topology_t topology;
    HwlocTopology::initialize(topology);
    const int num_cpus = hwloc_get_nbobjs_by_type(topology, HWLOC_OBJ_PU);
    HwlocTopology::destroy_topology(topology);
    _exit(num_cpus < 255 ? num_cpus : 254);
  }
  int status = 0;
  ASSERT_EQ(pid, waitpid(pid, &status, 0));
  ASSERT_TRUE(WIFEXITED(status));
  ASSERT_EQ(1, WEXITSTATUS(status));
}

}  // namespace parallel
}  // namespace mt_kahypar

#endif
