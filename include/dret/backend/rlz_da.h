//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/5/26.
//
// The document array compressed by relative Lempel-Ziv, as a backend (backend/backend.h), after
// Puglisi and Zhukova, Document Retrieval Hacks, SEA 2021, Section 3. A phrase copies a stretch of the
// reference or repeats one document; the parameters (rlz/params.h) give both of the paper's
// structures -- the run-length DA (no reference) and the RLZ-DA (runs of length 1) -- and the RLZ-DA
// with runs, the default. The parse is rlz/parse.h.
//
// Stored: the reference R, the phrase starts (a bitvector with rank and select: the paper's predecessor
// structure) and one source per phrase (p < |R|: copy from R[p]; p >= |R|: a run of document p - |R|).
// A range costs one predecessor search, then copies; the starts of the following phrases come from a
// cursor over the ones of the starts (Elias-Fano: the next set bit of the high part), not from one
// select per phrase.
//

#pragma once

#include <concepts>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>

#include <sdsl/bit_vectors.hpp>
#include <sdsl/int_vector.hpp>
#include <sdsl/io.hpp>
#include <sdsl/sd_vector.hpp>

#include "dret/backend/backend.h"
#include "dret/collection.h"
#include "dret/config.h"
#include "dret/fields.h"
#include "dret/index_base.h"
#include "dret/rlz/params.h"
#include "dret/rlz/parse.h"
#include "dret/size_report.h"

namespace dret::backend {

namespace rlz_internal {

// The first set bit of t_bv at or after t_pos, t_bv.size() if none.
inline std::size_t NextOne(const sdsl::bit_vector& t_bv, std::size_t t_pos) {
  const std::size_t n = t_bv.size();
  if (t_pos >= n) return n;
  const uint64_t* data = t_bv.data();
  std::size_t w = t_pos >> 6;
  uint64_t word = data[w] & (~uint64_t{0} << (t_pos & 63));
  const std::size_t words = (n + 63) >> 6;
  while (!word) {
    if (++w == words) return n;
    word = data[w];
  }
  const std::size_t r = (w << 6) + __builtin_ctzll(word);
  return r < n ? r : n;
}

// Elias-Fano starts with a plain high part: the cursor reads the ones in order.
template <typename T>
concept EliasFano = requires(const T& t_v) {
  { t_v.high } -> std::convertible_to<const sdsl::bit_vector&>;
  t_v.low;
  t_v.wl;
  t_v.high_1_select;
};

}  // namespace rlz_internal

template <typename TStorage = GenericStorage, uint8_t t_width = 8, typename TStarts = sdsl::sd_vector<>>
class RlzDA : public FieldsComponent<RlzDA<TStorage, t_width, TStarts>, TStorage, t_width> {
 public:
  using Base = FieldsComponent<RlzDA, TStorage, t_width>;
  using typename Base::size_type;
  using Starts = TStarts;

  explicit RlzDA(const TStorage& t_storage, rlz::Params t_params = {}) : Base(t_storage), params_(t_params) {
    rlz::Validate(params_);
  }

  RlzDA() = default;

  std::size_t operator()(std::size_t t_i) const {
    const std::size_t x = (*rank_)(t_i + 1) - 1;
    const std::size_t p = (*sources_)[x];
    if (p >= m_) return p - m_;
    return (*ref_)[p + t_i - (*select_)(x + 1)];
  }

  // Half-open range expansion: calls r(doc) for each position in [b, e).
  template <typename TReport>
  void operator()(std::size_t t_b, std::size_t t_e, TReport& t_report) const {
    Scan(t_b, t_e, [&t_report](std::size_t d) {
      t_report(d);
      return true;
    });
  }

  // Expansion of [b, e) by runs (backend.h, ExpandsRuns): a run phrase is one call, and so is each
  // stretch of equal documents inside a copy (the reference holds the DA's runs too).
  template <typename TReport>
  void ExpandRuns(std::size_t t_b, std::size_t t_e, TReport& t_report) const {
    std::size_t d = 0, l = 0;  // the stretch of copied positions not reported yet
    auto flush = [&] {
      if (l) t_report(d, l);
      l = 0;
    };
    ScanPhrases(
        t_b,
        t_e,
        [&](std::size_t t_d, std::size_t t_l) {
          flush();
          t_report(t_d, t_l);
          return true;
        },
        [&](std::size_t t_d) {
          if (l && t_d != d) flush();
          d = t_d;
          ++l;
          return true;
        });
    flush();
  }

  // In-order expansion of [b, e) that stops once f returns false.
  template <typename F>
  void ExpandUntil(std::size_t t_b, std::size_t t_e, F&& t_f) const {
    Scan(t_b, t_e, [&t_f](std::size_t d) { return static_cast<bool>(t_f(d)); });
  }

  std::size_t size() const { return starts_ ? starts_->size() : 0; }

  // The number of phrases and the reference length.
  std::size_t phrases() const { return sources_ ? sources_->size() : 0; }
  std::size_t reference_size() const { return m_; }

  const rlz::Params& params() const { return params_; }

  // The cache key of a component under t_params.
  static std::string Key(const JSON& t_keys, std::string_view t_name, const rlz::Params& t_params) {
    return PrefixedKey(t_keys, conf::kRlz, t_keys[t_name].template get<std::string>(), rlz::Term(t_params));
  }

  // Writes t_parse to the cache under t_params' keys (consumes its starts).
  static void Store(rlz::Parse& t_parse, const rlz::Params& t_params, Config& t_config) {
    const auto key_starts = Key(t_config.keys, conf::kDaRlzStarts, t_params);
    sdsl::bit_vector heads(t_parse.n, 0);
    for (auto s : t_parse.starts) heads[s] = 1;
    t_parse.starts = {};
    TStarts starts(heads);
    sdsl::util::clear(heads);

    sdsl::store_to_cache(t_parse.ref, Key(t_config.keys, conf::kDaRlzRef, t_params), t_config, true);
    sdsl::store_to_cache(starts, key_starts, t_config, true);
    typename TStarts::rank_1_type rank(&starts);
    sdsl::store_to_cache(rank, key_starts, t_config, true);
    typename TStarts::select_1_type select(&starts);
    sdsl::store_to_cache(select, key_starts, t_config, true);
    sdsl::store_to_cache(t_parse.sources, Key(t_config.keys, conf::kDaRlzSources, t_params), t_config, true);
  }

 protected:
  friend Base;

  // The structures, in the order they are serialized and read back (dret/fields.h).
  template <typename TSelf>
  static auto Fields(TSelf& t_self) {
    auto key = [&t_self](std::string_view t_name) {
      return [&t_self, t_name](const JSON& k) { return Key(k, t_name, t_self.params_); };
    };
    return std::tuple{Item("ref", t_self.ref_, key(conf::kDaRlzRef)),
                      Item("starts", t_self.starts_, key(conf::kDaRlzStarts)),
                      Rank<TStarts>("starts_rank", t_self.rank_, key(conf::kDaRlzStarts)),
                      Select<TStarts>("starts_select", t_self.select_, key(conf::kDaRlzStarts)),
                      Item("sources", t_self.sources_, key(conf::kDaRlzSources))};
  }

  void OnLoad() { m_ = ref_->size(); }

  // t_emit(d) for the positions of [b, e) in order, until it returns false.
  template <typename TEmit>
  void Scan(std::size_t t_b, std::size_t t_e, TEmit&& t_emit) const {
    ScanPhrases(
        t_b,
        t_e,
        [&t_emit](std::size_t d, std::size_t l) {
          for (; l > 0; --l)
            if (!t_emit(d)) return false;
          return true;
        },
        t_emit);
  }

  // The phrases over [b, e) in order: t_run(d, l) for the l positions of a run phrase inside the
  // range, t_copy(d) for each position of a copy; either stops the scan by returning false.
  template <typename TRun, typename TCopy>
  void ScanPhrases(std::size_t t_b, std::size_t t_e, TRun&& t_run, TCopy&& t_copy) const {
    if (t_b >= t_e) return;
    const std::size_t n = starts_->size();
    const std::size_t z = sources_->size();
    std::size_t x = (*rank_)(t_b + 1) - 1;

    [[maybe_unused]] std::size_t high = 0;
    std::size_t start;
    if constexpr (rlz_internal::EliasFano<TStarts>) {
      high = starts_->high_1_select(x + 1);
      start = ((high - x) << starts_->wl) | (starts_->wl ? static_cast<std::size_t>(starts_->low[x]) : 0);
    } else {
      start = (*select_)(x + 1);
    }

    for (std::size_t i = t_b;;) {
      std::size_t next = n;
      if (x + 1 < z) {
        if constexpr (rlz_internal::EliasFano<TStarts>) {
          high = rlz_internal::NextOne(starts_->high, high + 1);
          next = ((high - (x + 1)) << starts_->wl) | (starts_->wl ? static_cast<std::size_t>(starts_->low[x + 1]) : 0);
        } else {
          next = (*select_)(x + 2);
        }
      }
      const std::size_t end = next < t_e ? next : t_e;
      const std::size_t p = (*sources_)[x];
      if (p >= m_) {
        if (!t_run(p - m_, end - i)) return;
        i = end;
      } else {
        for (std::size_t j = p + (i - start); i < end; ++i, ++j)
          if (!t_copy(static_cast<std::size_t>((*ref_)[j]))) return;
      }
      if (end == t_e) return;
      ++x;
      start = next;
    }
  }

  rlz::Params params_;
  const sdsl::int_vector<>* ref_ = nullptr;
  const TStarts* starts_ = nullptr;
  const typename TStarts::rank_1_type* rank_ = nullptr;
  const typename TStarts::select_1_type* select_ = nullptr;
  const sdsl::int_vector<>* sources_ = nullptr;
  std::size_t m_ = 0;
};

// The DA (EnsureDA, dret/collection.h), then the parse under the backend's parameters, unless cached.
template <typename TStorage, uint8_t t_width, typename TStarts>
void construct(RlzDA<TStorage, t_width, TStarts>& t_backend, Config& t_config) {
  using Backend = RlzDA<TStorage, t_width, TStarts>;
  EnsureDA<t_width>(t_config);

  const auto& params = t_backend.params();
  const auto key_ref = Backend::Key(t_config.keys, conf::kDaRlzRef, params);
  const auto key_starts = Backend::Key(t_config.keys, conf::kDaRlzStarts, params);
  const auto key_sources = Backend::Key(t_config.keys, conf::kDaRlzSources, params);
  if (sdsl::cache_file_exists<sdsl::int_vector<>>(key_ref, t_config)
      && sdsl::cache_file_exists<TStarts>(key_starts, t_config)
      && sdsl::cache_file_exists<typename TStarts::rank_1_type>(key_starts, t_config)
      && sdsl::cache_file_exists<typename TStarts::select_1_type>(key_starts, t_config)
      && sdsl::cache_file_exists<sdsl::int_vector<>>(key_sources, t_config))
    return;

  auto event = sdsl::memory_monitor::event(key_sources);
  sdsl::int_vector<> da;
  if (!sdsl::load_from_cache(da, t_config.keys[conf::kDA].get<std::string>(), t_config, true))
    throw std::invalid_argument("rlz: the document array is not in the cache");

  auto parse = rlz::Build(da, params);
  sdsl::util::clear(da);
  Backend::Store(parse, params, t_config);
}

}  // namespace dret::backend
