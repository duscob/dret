//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/5/26.
//
// The one parallel loop of the RLZ build (rlz/reference.h, rlz/parse.h): tasks handed out in order to a
// pool of threads. Every caller writes each task's result to its own slot, or adds commutatively, so
// the result does not depend on the number of threads.
//

#pragma once

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <thread>
#include <vector>

namespace dret::rlz {

// The number of threads t_threads asks for (0: the hardware's), never more than t_tasks.
inline uint64_t ThreadsFor(uint32_t t_threads, uint64_t t_tasks) {
  const uint64_t threads = t_threads ? t_threads : std::max(1u, std::thread::hardware_concurrency());
  return std::max<uint64_t>(1, std::min(threads, t_tasks));
}

// t_task(i) for i in [0, t_tasks), on ThreadsFor(t_threads, t_tasks) threads.
template <typename TTask>
void ParallelFor(uint64_t t_tasks, uint32_t t_threads, TTask&& t_task) {
  std::atomic<uint64_t> next{0};
  auto work = [&] {
    for (uint64_t i; (i = next.fetch_add(1)) < t_tasks;) t_task(i);
  };
  std::vector<std::jthread> pool;
  for (uint64_t t = 1; t < ThreadsFor(t_threads, t_tasks); ++t) pool.emplace_back(work);
  work();
}

}  // namespace dret::rlz
