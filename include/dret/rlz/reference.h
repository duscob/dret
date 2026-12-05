//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/5/26.
//
// Reference selection for the RLZ parse of the document array (rlz/params.h): the reference is a
// concatenation of segments of the DA, in DA order.
//
//   none     the empty reference
//   random   ceil(ref_fraction * n / segment) segments of `segment` cells (the last segment of the DA
//            may be shorter), chosen uniformly without replacement by a std::mt19937_64 seeded with
//            `seed`. The draw uses the engine's raw output (no std distribution, whose results the
//            standard leaves to the library), so a seed gives the same reference everywhere.
//

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

#include <sdsl/int_vector.hpp>
#include <sdsl/util.hpp>

#include "dret/rlz/params.h"

namespace dret::rlz {

// The start of each chosen segment, in increasing order.
inline std::vector<uint64_t> RandomSegments(uint64_t t_n, const Params& t_p) {
  if (t_n == 0) return {};
  const uint64_t s = t_p.segment;
  const uint64_t n_seg = (t_n + s - 1) / s;
  const auto target = static_cast<uint64_t>(std::ceil(t_p.ref_fraction * static_cast<double>(t_n)));
  const uint64_t want = std::clamp<uint64_t>((target + s - 1) / s, 1, n_seg);

  // A partial Fisher-Yates shuffle of the segment indices.
  std::vector<uint64_t> idx(n_seg);
  for (uint64_t i = 0; i < n_seg; ++i) idx[i] = i;
  std::mt19937_64 rng(t_p.seed);
  for (uint64_t i = 0; i < want; ++i) std::swap(idx[i], idx[i + rng() % (n_seg - i)]);
  idx.resize(want);
  std::sort(idx.begin(), idx.end());
  for (auto& i : idx) i *= s;
  return idx;
}

// The reference of t_da under t_p, with t_da's width.
inline sdsl::int_vector<> SelectReference(const sdsl::int_vector<>& t_da, const Params& t_p) {
  sdsl::int_vector<> ref(0, 0, t_da.width());
  if (t_p.selection == Selection::kNone) return ref;
  if (t_p.selection != Selection::kRandom) throw std::invalid_argument("rlz: unknown reference selection");

  const auto starts = RandomSegments(t_da.size(), t_p);
  uint64_t size = 0;
  for (auto b : starts) size += std::min<uint64_t>(t_p.segment, t_da.size() - b);
  ref.resize(size);
  uint64_t k = 0;
  for (auto b : starts) {
    const uint64_t e = std::min<uint64_t>(b + t_p.segment, t_da.size());
    for (uint64_t i = b; i < e; ++i) ref[k++] = t_da[i];
  }
  return ref;
}

}  // namespace dret::rlz
