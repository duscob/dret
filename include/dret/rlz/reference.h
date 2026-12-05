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
//   kmer     as many segments, chosen greedily by their k-mers (Puglisi and Zhukova, SEA 2021, Section
//            3.1, after Liao et al., WWW 2016). The DA is cut into segments of `segment` cells; f(x) is
//            the number of occurrences of the k-mer x in the DA; a segment scores the l_p norm, over the
//            distinct k-mers inside it, of their f. The best segment joins the reference and each of its
//            k-mers' f drops by the k-mer's occurrences in it (the paper), or to 0 with `zero` (Liao
//            et al.); repeat until the target size.
//
// The k-mer details:
//   - A k-mer is a Karp-Rabin fingerprint modulo 2^61 - 1, and f is counted in a table of 2^h 32-bit
//     counters indexed by fingerprint, h = min(28, ceil(log2 n)) (at most 1 GiB). Fingerprints that
//     share a counter merge their counts: the score is a heuristic, and the table bounds the memory.
//   - Scores only decrease as the reference grows, so a lazy max-heap is exact: pop the best stored
//     score, rescore the segment from its cells, take it if it still beats the next stored score, else
//     push it back. Ties go to the leftmost segment. With p = 0.5 the score is a sum of square roots,
//     which IEEE arithmetic rounds the same everywhere; the 1/p power is monotone and left out.
//   - Counting and the first scores run on `threads` threads; the counts are sums and each score has
//     its own slot, so the reference does not depend on the thread count.
//   - The greedy order does not depend on the target size, which only says where it stops: the
//     references of every ref_fraction (and runs) are prefixes of one order. The order of the last
//     selection (DA contents, segment, k, p, update) is kept in memory for the process, so a sweep
//     over fractions, the largest first, selects once (kmer::OrderMemo).
//

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <mutex>
#include <queue>
#include <random>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include <sdsl/int_vector.hpp>
#include <sdsl/util.hpp>

#include "dret/rlz/parallel.h"
#include "dret/rlz/params.h"

namespace dret::rlz {

// The number of segments the target size asks for.
inline uint64_t SegmentsWanted(uint64_t t_n, const Params& t_p) {
  const uint64_t s = t_p.segment;
  const uint64_t n_seg = (t_n + s - 1) / s;
  const auto target = static_cast<uint64_t>(std::ceil(t_p.ref_fraction * static_cast<double>(t_n)));
  return std::clamp<uint64_t>((target + s - 1) / s, 1, n_seg);
}

// The start of each chosen segment, in increasing order.
inline std::vector<uint64_t> RandomSegments(uint64_t t_n, const Params& t_p) {
  if (t_n == 0) return {};
  const uint64_t s = t_p.segment;
  const uint64_t n_seg = (t_n + s - 1) / s;
  const uint64_t want = SegmentsWanted(t_n, t_p);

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

namespace kmer {

constexpr uint64_t kMod = (uint64_t{1} << 61) - 1;
constexpr uint64_t kBase = 0x1f3a5c7e9b2d4f61ULL % kMod;

inline uint64_t MulMod(uint64_t t_a, uint64_t t_b) {
  const __uint128_t r = static_cast<__uint128_t>(t_a) * t_b;
  uint64_t x = static_cast<uint64_t>(r & kMod) + static_cast<uint64_t>(r >> 61);
  while (x >= kMod) x -= kMod;
  return x;
}

inline uint64_t AddMod(uint64_t t_a, uint64_t t_b) {
  const uint64_t x = t_a + t_b;
  return x >= kMod ? x - kMod : x;
}

// The fingerprints of the k-mers of a sequence and the counter table of their frequencies.
class Counter {
 public:
  Counter(const sdsl::int_vector<>& t_da, uint32_t t_k) : da_(t_da), k_(t_k) {
    const uint64_t n = da_.size();
    bits_ = 10;
    while (bits_ < 28 && (uint64_t{1} << bits_) < n) ++bits_;
    table_.assign(uint64_t{1} << bits_, 0);
    top_ = 1;  // kBase^(k - 1)
    for (uint32_t i = 1; i < k_; ++i) top_ = MulMod(top_, kBase);
  }

  // t_f(fingerprint) for the k-mers starting in [t_b, t_e), in order (each must end inside the DA).
  template <typename F>
  void ForEach(uint64_t t_b, uint64_t t_e, F&& t_f) const {
    if (t_b >= t_e) return;
    uint64_t h = 0;
    for (uint64_t i = t_b; i < t_b + k_; ++i) h = AddMod(MulMod(h, kBase), Sym(i));
    t_f(h);
    for (uint64_t i = t_b + 1; i < t_e; ++i) {
      h = AddMod(h, kMod - MulMod(Sym(i - 1), top_));
      h = AddMod(MulMod(h, kBase), Sym(i + k_ - 1));
      t_f(h);
    }
  }

  // The k-mers starting in [t_b, t_e) whose k cells lie inside [t_b, t_e) (a segment's).
  template <typename F>
  void ForEachInside(uint64_t t_b, uint64_t t_e, F&& t_f) const {
    if (t_e - t_b >= k_) ForEach(t_b, t_e - k_ + 1, t_f);
  }

  // f over the whole DA, in chunks of window starts on t_threads threads.
  void CountAll(uint32_t t_threads) {
    const uint64_t n = da_.size();
    if (n < k_) return;
    const uint64_t windows = n - k_ + 1, chunk = uint64_t{1} << 22;
    ParallelFor((windows + chunk - 1) / chunk, t_threads, [&](uint64_t c) {
      ForEach(c * chunk, std::min(windows, (c + 1) * chunk), [this](uint64_t h) {
        std::atomic_ref<uint32_t>(table_[Slot(h)]).fetch_add(1, std::memory_order_relaxed);
      });
    });
  }

  uint32_t& operator[](uint64_t t_h) { return table_[Slot(t_h)]; }
  uint32_t operator[](uint64_t t_h) const { return table_[Slot(t_h)]; }

 private:
  uint64_t Sym(uint64_t t_i) const { return (da_[t_i] + 1) % kMod; }
  uint64_t Slot(uint64_t t_h) const { return (t_h * 0x9E3779B97F4A7C15ULL) >> (64 - bits_); }

  const sdsl::int_vector<>& da_;
  uint32_t k_;
  uint32_t bits_;
  uint64_t top_;
  std::vector<uint32_t> table_;
};

// The distinct k-mers inside [t_b, t_e) with their occurrences there, by increasing fingerprint.
inline std::vector<std::pair<uint64_t, uint32_t>> SegmentKmers(const Counter& t_counter, uint64_t t_b, uint64_t t_e) {
  std::vector<uint64_t> hs;
  t_counter.ForEachInside(t_b, t_e, [&hs](uint64_t h) { hs.push_back(h); });
  std::sort(hs.begin(), hs.end());
  std::vector<std::pair<uint64_t, uint32_t>> out;
  for (std::size_t i = 0; i < hs.size();) {
    std::size_t j = i;
    while (j < hs.size() && hs[j] == hs[i]) ++j;
    out.emplace_back(hs[i], static_cast<uint32_t>(j - i));
    i = j;
  }
  return out;
}

inline double Score(const Counter& t_counter, const std::vector<std::pair<uint64_t, uint32_t>>& t_kmers, double t_p) {
  double score = 0;
  for (const auto& [h, c] : t_kmers) {
    const double f = t_counter[h];
    score += t_p == 0.5 ? std::sqrt(f) : std::pow(f, t_p);
  }
  return score;
}

// The greedy order of the last k-mer selection of the process, and what it depends on.
struct OrderMemo {
  uint64_t da_hash = 0;
  uint64_t n = 0;
  uint32_t segment = 0;
  uint32_t k = 0;
  double p = 0;
  bool zero = false;
  std::vector<uint64_t> order;  // segment indices in the order chosen

  bool Matches(uint64_t t_hash, uint64_t t_n, const Params& t_p) const {
    return !order.empty() && da_hash == t_hash && n == t_n && segment == t_p.segment && k == t_p.k && p == t_p.p
           && zero == t_p.zero;
  }
};

inline OrderMemo& Memo() {
  static OrderMemo memo;
  return memo;
}

inline std::mutex& MemoMutex() {
  static std::mutex mutex;
  return mutex;
}

// Forgets the kept order (tests).
inline void ClearMemo() {
  std::lock_guard lock(MemoMutex());
  Memo() = {};
}

// A hash of the DA's cells (and width), for the memo's key.
inline uint64_t HashOf(const sdsl::int_vector<>& t_da) {
  const auto bytes = ((t_da.bit_size() + 63) / 64) * 8;
  const auto h = std::hash<std::string_view>{}(std::string_view(reinterpret_cast<const char*>(t_da.data()), bytes));
  return h ^ (static_cast<uint64_t>(t_da.width()) << 56);
}

}  // namespace kmer

// The start of each chosen segment, in increasing order.
inline std::vector<uint64_t> KmerSegments(const sdsl::int_vector<>& t_da, const Params& t_p) {
  const uint64_t n = t_da.size();
  if (n == 0) return {};
  const uint64_t s = t_p.segment;
  const uint64_t n_seg = (n + s - 1) / s;
  const uint64_t want = SegmentsWanted(n, t_p);
  auto bounds = [n, s](uint64_t t_seg) { return std::pair{t_seg * s, std::min(n, (t_seg + 1) * s)}; };
  auto finish = [s](std::vector<uint64_t> t_chosen) {
    std::sort(t_chosen.begin(), t_chosen.end());
    for (auto& g : t_chosen) g *= s;
    return t_chosen;
  };

  const uint64_t da_hash = kmer::HashOf(t_da);
  {
    std::lock_guard lock(kmer::MemoMutex());
    const auto& memo = kmer::Memo();
    if (memo.Matches(da_hash, n, t_p) && memo.order.size() >= want)
      return finish({memo.order.begin(), memo.order.begin() + static_cast<std::ptrdiff_t>(want)});
  }

  kmer::Counter counter(t_da, t_p.k);
  counter.CountAll(t_p.threads);

  std::vector<double> scores(n_seg);
  const uint64_t block = 256;
  ParallelFor((n_seg + block - 1) / block, t_p.threads, [&](uint64_t t_block) {
    for (uint64_t g = t_block * block; g < std::min(n_seg, (t_block + 1) * block); ++g) {
      const auto [b, e] = bounds(g);
      scores[g] = kmer::Score(counter, kmer::SegmentKmers(counter, b, e), t_p.p);
    }
  });

  // Best score first; ties to the leftmost segment.
  struct Entry {
    double score;
    uint64_t seg;
    bool operator<(const Entry& t_o) const { return score < t_o.score || (score == t_o.score && seg > t_o.seg); }
  };
  std::priority_queue<Entry> heap;
  for (uint64_t g = 0; g < n_seg; ++g) heap.push({scores[g], g});
  scores = {};

  std::vector<uint64_t> chosen;
  while (chosen.size() < want && !heap.empty()) {
    const auto top = heap.top();
    heap.pop();
    const auto [b, e] = bounds(top.seg);
    const auto kmers = kmer::SegmentKmers(counter, b, e);
    const Entry now{kmer::Score(counter, kmers, t_p.p), top.seg};
    if (!heap.empty() && now < heap.top()) {
      heap.push(now);
      continue;
    }
    chosen.push_back(top.seg);
    for (const auto& [h, c] : kmers) counter[h] = t_p.zero ? 0 : counter[h] - std::min(counter[h], c);
  }
  {
    std::lock_guard lock(kmer::MemoMutex());
    auto& memo = kmer::Memo();
    if (!memo.Matches(da_hash, n, t_p) || memo.order.size() < chosen.size())
      memo = {da_hash, n, t_p.segment, t_p.k, t_p.p, t_p.zero, chosen};
  }
  return finish(std::move(chosen));
}

// The segments starting at t_starts, concatenated.
inline sdsl::int_vector<> Concatenate(const sdsl::int_vector<>& t_da,
                                      const std::vector<uint64_t>& t_starts,
                                      uint64_t t_segment) {
  uint64_t size = 0;
  for (auto b : t_starts) size += std::min<uint64_t>(t_segment, t_da.size() - b);
  sdsl::int_vector<> ref(size, 0, t_da.width());
  uint64_t k = 0;
  for (auto b : t_starts) {
    const uint64_t e = std::min<uint64_t>(b + t_segment, t_da.size());
    for (uint64_t i = b; i < e; ++i) ref[k++] = t_da[i];
  }
  return ref;
}

// The reference of t_da under t_p, with t_da's width.
inline sdsl::int_vector<> SelectReference(const sdsl::int_vector<>& t_da, const Params& t_p) {
  switch (t_p.selection) {
    case Selection::kNone:
      return sdsl::int_vector<>(0, 0, t_da.width());
    case Selection::kRandom:
      return Concatenate(t_da, RandomSegments(t_da.size(), t_p), t_p.segment);
    case Selection::kKmer:
      return Concatenate(t_da, KmerSegments(t_da, t_p), t_p.segment);
  }
  throw std::invalid_argument("rlz: unknown reference selection");
}

}  // namespace dret::rlz
