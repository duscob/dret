//
// Optional, zero-overhead-by-default phase profiler for the sampled-tree
// document-listing query path (SampledTreeCore, and the count in DocIndex).
//
// Enabled only when the translation unit is compiled with
// -DDRET_DOC_LIST_PROFILE; otherwise this header defines nothing and the
// instrumentation in sampled_tree_core.h and doc_index.h compiles out entirely.
//
// Purpose: split a query's time into its four phases so the combine-vs-expand
// trade-off behind the block-size U-shape (Page vs Revision) can be measured
// directly, together with per-query structural counts (covers, boundary
// positions, distinct documents). See the journal experiments discussion.
//

#pragma once

#ifdef DRET_DOC_LIST_PROFILE

#include <x86intrin.h>

#include <cstdint>

namespace dret {

// The phase clock: the TSC, as the per-pattern timer of bm_doc_list. steady_clock::now() costs 1.4 us
// on an HPET clocksource, more than most phases. bm_doc_list converts ticks to ns with its calibrated
// factor. Where the TSC is not synchronized across cores, pin the process to one (taskset -c).
inline std::uint64_t ProfileTicks() {
  return __rdtsc();
}

// Single-threaded accumulator (the benchmark runs one thread). Times are in
// TSC ticks (ProfileTicks), summed over every Search() call since the last reset().
struct SearchProfile {
  std::uint64_t ticks_count = 0;    // Count(): map the pattern to the SA range
  std::uint64_t ticks_cover = 0;    // computeCoverFull(): locate the in-range covers
  std::uint64_t ticks_expand = 0;   // the backend over the uncovered ranges
  std::uint64_t ticks_combine = 0;  // the stored lists of the covering nodes

  std::uint64_t n_queries = 0;       // Search() calls
  std::uint64_t n_nodes = 0;         // covers combined (summed over queries)
  std::uint64_t n_raw_positions = 0; // boundary positions expanded (summed)
  std::uint64_t n_docs = 0;          // distinct documents returned (summed)
  std::uint64_t n_listed = 0;        // documents read from the stored lists, repeats included (summed)

  void reset() { *this = SearchProfile{}; }
};

// Process-wide instance; reset by the benchmark before each timed sweep point.
inline SearchProfile& search_profile() {
  static SearchProfile p;
  return p;
}

}  // namespace dret

#endif  // DRET_DOC_LIST_PROFILE
