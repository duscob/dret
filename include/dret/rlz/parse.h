//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/5/26.
//
// The RLZ parse of the document array (rlz/params.h; the backend is backend/rlz_da.h).
//
// Greedy, left to right: at each position i, the longest prefix of DA[i..] that occurs in the
// reference R (Matcher, over the suffix array of R) against the run of DA[i] (length 1 when runs are
// off); the longer becomes the phrase, a run on ties (it decodes by a fill, not a copy). A run of 1 is
// the paper's literal, so every position starts a phrase of length >= 1.
//
// The DA is parsed in fixed chunks of kChunkCells cells, no phrase crossing a chunk boundary, by as many
// threads as asked. The chunk length is a constant, not derived from the thread count, so the parse is
// the same on any machine; it costs at most one phrase per boundary.
//
// Pruning drops the reference cells no copy reads and renumbers the copies' sources; every cell of a
// copied stretch is kept, so each copy stays contiguous in the pruned reference.
//
// The sources are encoded for the backend: p < |R| a copy from R[p], p >= |R| a run of document p - |R|.
//

#pragma once

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <stdexcept>
#include <thread>
#include <utility>
#include <vector>

#include <sdsl/int_vector.hpp>
#include <sdsl/qsufsort.hpp>
#include <sdsl/util.hpp>

#include "dret/rlz/params.h"
#include "dret/rlz/reference.h"

namespace dret::rlz {

constexpr uint64_t kChunkCells = uint64_t{1} << 24;

// Longest-prefix matches in a reference, by refining a suffix-array interval one cell at a time.
class Matcher {
 public:
  explicit Matcher(const sdsl::int_vector<>& t_ref) : ref_(t_ref), m_(t_ref.size()) {
    if (m_ == 0) return;
    // qsufsort wants symbols >= 1 and a 0 terminator.
    sdsl::int_vector<> text(m_ + 1, 0, 64);
    for (uint64_t j = 0; j < m_; ++j) text[j] = ref_[j] + 1;
    text[m_] = 0;
    sdsl::qsufsort::construct_sa(sa_, text);
  }

  // The longest prefix of t_seq[t_i, t_end) in the reference: (its start in the reference, its length),
  // length 0 when t_seq[t_i] does not occur there.
  std::pair<uint64_t, uint64_t> Longest(const sdsl::int_vector<>& t_seq, uint64_t t_i, uint64_t t_end) const {
    if (m_ == 0) return {0, 0};
    uint64_t lo = 0, hi = m_ + 1, l = 0;
    // The symbol l cells into the suffix at sa_[k]: 0 past the end of the reference, else value + 1.
    auto sym = [this, &l](uint64_t k) -> uint64_t {
      const uint64_t p = sa_[k] + l;
      return p < m_ ? ref_[p] + 1 : 0;
    };
    while (t_i + l < t_end) {
      if (hi - lo == 1) {
        // One candidate left: extend it directly.
        for (uint64_t j = sa_[lo] + l; t_i + l < t_end && j < m_ && ref_[j] == t_seq[t_i + l]; ++j) ++l;
        break;
      }
      const uint64_t c = t_seq[t_i + l] + 1;
      // The interval is sorted by this symbol: if both ends have it, every suffix does.
      if (sym(lo) == c && sym(hi - 1) == c) {
        ++l;
        continue;
      }
      uint64_t a = lo, b = hi;  // first k with sym(k) >= c
      while (a < b) {
        const uint64_t mid = a + (b - a) / 2;
        if (sym(mid) < c)
          a = mid + 1;
        else
          b = mid;
      }
      uint64_t a2 = a, b2 = hi;  // first k with sym(k) > c
      while (a2 < b2) {
        const uint64_t mid = a2 + (b2 - a2) / 2;
        if (sym(mid) <= c)
          a2 = mid + 1;
        else
          b2 = mid;
      }
      if (a == a2) break;
      lo = a;
      hi = a2;
      ++l;
    }
    return {l == 0 ? 0 : static_cast<uint64_t>(sa_[lo]), l};
  }

 private:
  const sdsl::int_vector<>& ref_;
  uint64_t m_;
  sdsl::int_vector<> sa_;
};

// A parse before pruning and encoding: where each phrase starts, and its source -- a reference
// position, or, with kRunBit set, the document of a run.
struct RawParse {
  static constexpr uint64_t kRunBit = uint64_t{1} << 63;
  std::vector<uint64_t> starts;
  std::vector<uint64_t> sources;
  std::vector<uint64_t> lengths;
};

inline void ParseRange(const sdsl::int_vector<>& t_da,
                       const Matcher& t_matcher,
                       bool t_runs,
                       uint64_t t_b,
                       uint64_t t_e,
                       RawParse& t_out) {
  for (uint64_t i = t_b; i < t_e;) {
    const uint64_t d = t_da[i];
    uint64_t run = 1;
    if (t_runs)
      while (i + run < t_e && t_da[i + run] == d) ++run;
    const auto [src, len] = t_matcher.Longest(t_da, i, t_e);
    t_out.starts.push_back(i);
    if (len > run) {
      t_out.sources.push_back(src);
      t_out.lengths.push_back(len);
      i += len;
    } else {
      t_out.sources.push_back(RawParse::kRunBit | d);
      t_out.lengths.push_back(run);
      i += run;
    }
  }
}

// The greedy parse of t_da against t_ref, in chunks of t_chunk cells on t_threads threads (0: the
// hardware's). t_chunk is kChunkCells for every index; tests pass smaller ones to reach the boundaries.
inline RawParse ParseDA(const sdsl::int_vector<>& t_da,
                        const sdsl::int_vector<>& t_ref,
                        bool t_runs,
                        uint32_t t_threads,
                        uint64_t t_chunk = kChunkCells) {
  const Matcher matcher(t_ref);
  const uint64_t n = t_da.size();
  const uint64_t n_chunks = (n + t_chunk - 1) / t_chunk;
  std::vector<RawParse> parts(n_chunks);

  uint64_t threads = t_threads ? t_threads : std::max(1u, std::thread::hardware_concurrency());
  threads = std::max<uint64_t>(1, std::min(threads, n_chunks));
  std::atomic<uint64_t> next{0};
  auto work = [&] {
    for (uint64_t c; (c = next.fetch_add(1)) < n_chunks;)
      ParseRange(t_da, matcher, t_runs, c * t_chunk, std::min(n, (c + 1) * t_chunk), parts[c]);
  };
  {
    std::vector<std::jthread> pool;
    for (uint64_t t = 1; t < threads; ++t) pool.emplace_back(work);
    work();
  }

  RawParse parse;
  uint64_t z = 0;
  for (const auto& p : parts) z += p.starts.size();
  parse.starts.reserve(z);
  parse.sources.reserve(z);
  parse.lengths.reserve(z);
  for (auto& p : parts) {
    parse.starts.insert(parse.starts.end(), p.starts.begin(), p.starts.end());
    parse.sources.insert(parse.sources.end(), p.sources.begin(), p.sources.end());
    parse.lengths.insert(parse.lengths.end(), p.lengths.begin(), p.lengths.end());
    p = RawParse{};
  }
  return parse;
}

// Drops the cells of t_ref no copy of t_parse reads, and renumbers the copies' sources.
inline void Prune(sdsl::int_vector<>& t_ref, RawParse& t_parse) {
  const uint64_t m = t_ref.size();
  if (m == 0) return;
  if (m >= (uint64_t{1} << 32)) throw std::invalid_argument("rlz: references of 2^32 cells or more are not pruned");
  // Coverage by a difference array; modulo 2^32 is exact, as fewer than 2^32 phrases cover a cell.
  std::vector<uint32_t> cover(m + 1, 0);
  for (uint64_t x = 0; x < t_parse.sources.size(); ++x) {
    if (t_parse.sources[x] & RawParse::kRunBit) continue;
    ++cover[t_parse.sources[x]];
    --cover[t_parse.sources[x] + t_parse.lengths[x]];
  }
  // cover[j] becomes the new position of cell j (the kept cells before it).
  uint32_t depth = 0, kept = 0;
  uint64_t k = 0;
  for (uint64_t j = 0; j < m; ++j) {
    depth += cover[j];
    cover[j] = kept;
    if (depth != 0) {
      t_ref[k++] = t_ref[j];
      ++kept;
    }
  }
  t_ref.resize(k);
  for (auto& s : t_parse.sources)
    if (!(s & RawParse::kRunBit)) s = cover[s];
}

// What the backend stores.
struct Parse {
  uint64_t n = 0;                // the DA's length
  sdsl::int_vector<> ref;        // the reference, bit-compressed
  std::vector<uint64_t> starts;  // where each phrase starts
  sdsl::int_vector<> sources;    // p < |ref|: copy from ref[p]; else a run of document p - |ref|
};

// The reference, the parse, the pruning and the encoding of t_da under t_p.
inline Parse Build(const sdsl::int_vector<>& t_da, const Params& t_p, uint64_t t_chunk = kChunkCells) {
  Validate(t_p);
  Parse out;
  out.n = t_da.size();
  out.ref = SelectReference(t_da, t_p);
  auto raw = ParseDA(t_da, out.ref, t_p.runs, t_p.threads, t_chunk);
  if (t_p.prune) Prune(out.ref, raw);
  raw.lengths = {};

  const uint64_t m = out.ref.size();
  out.sources = sdsl::int_vector<>(raw.sources.size(), 0, 64);
  for (uint64_t x = 0; x < raw.sources.size(); ++x) {
    const auto s = raw.sources[x];
    out.sources[x] = (s & RawParse::kRunBit) ? m + (s & ~RawParse::kRunBit) : s;
  }
  sdsl::util::bit_compress(out.sources);
  sdsl::util::bit_compress(out.ref);
  out.starts = std::move(raw.starts);
  return out;
}

}  // namespace dret::rlz
