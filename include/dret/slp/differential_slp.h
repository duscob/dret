//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 4/22/26.
//

#pragma once

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <vector>

#include <sdsl/bit_vectors.hpp>
#include <sdsl/enc_vector.hpp>
#include <sdsl/int_vector.hpp>
#include <sdsl/io.hpp>
#include <sdsl/util.hpp>

#include <grammar/differential_slp.h>
#include <grammar/re_pair.h>
#include <grammar/slp.h>
#include <grammar/slp_helper.h>
#include <grammar/utility.h>

#include "dret/slp/basic_slp_span_length.h"
#include "dret/cache_components.h"
#include "dret/config.h"
#include "dret/size_report.h"

namespace dret {

template <typename TSLP = grammar::SLP<sdsl::int_vector<>, sdsl::int_vector<>>,
          typename TRoots = sdsl::int_vector<>,
          typename TSpanSums = sdsl::int_vector<>,
          typename TSamples = sdsl::int_vector<>,
          typename TSampleRootsPos = sdsl::enc_vector<>,
          typename TBV = sdsl::sd_vector<>>
class DifferentialSLP : public TSLP {
 public:
  using size_type = std::size_t;
  using BaseSLP = TSLP;

  DifferentialSLP() = default;

  template <typename TOtherSLP,
            typename TOtherRoots,
            typename TOtherSpanSums,
            typename TOtherSamples,
            typename TOtherSampleRootsPos,
            typename TOtherBV,
            typename ActionSLPRules = grammar::NoAction,
            typename ActionSLPLengths = grammar::NoAction,
            typename ActionIntContainers = grammar::NoAction>
  DifferentialSLP(
      const DifferentialSLP<TOtherSLP, TOtherRoots, TOtherSpanSums, TOtherSamples, TOtherSampleRootsPos, TOtherBV>&
          other,
      ActionSLPRules&& action_slp_rules = grammar::NoAction(),
      ActionSLPLengths&& action_slp_lengths = grammar::NoAction(),
      ActionIntContainers&& action_int_containers = grammar::NoAction())
      : TSLP(static_cast<const TOtherSLP&>(other),
             std::forward<ActionSLPRules>(action_slp_rules),
             std::forward<ActionSLPLengths>(action_slp_lengths)),
        seq_size_{other.SeqSize()},
        diff_base_seq_{other.DiffBaseSeq()},
        diff_base_sums_{other.DiffBaseSums()} {
    grammar::Construct(roots_, other.GetRoots());
    action_int_containers(roots_);
    grammar::Construct(span_sums_, other.GetSpanSums());
    action_int_containers(span_sums_);
    grammar::Construct(samples_, other.GetSamples());
    action_int_containers(samples_);
    grammar::Construct(sample_roots_pos_, other.GetSampleRootsPos());
    action_int_containers(sample_roots_pos_);

    grammar::Construct(samples_pos_, other.GetSamplesPos());
    samples_pos_rank_ = typename TBV::rank_1_type(&samples_pos_);
    samples_pos_select_ = typename TBV::select_1_type(&samples_pos_);
  }

  const auto& GetRoots() const {
    return roots_;
  }

  const auto& GetSpanSums() const {
    return span_sums_;
  }

  const auto& GetSamples() const {
    return samples_;
  }

  const auto& GetSampleRootsPos() const {
    return sample_roots_pos_;
  }

  const auto& GetSamplesPos() const {
    return samples_pos_;
  }

  auto SeqSize() const {
    return seq_size_;
  }

  auto DiffBaseSeq() const {
    return diff_base_seq_;
  }

  auto DiffBaseSums() const {
    return diff_base_sums_;
  }

  auto MakeWrapper() const {
    return grammar::MakeDifferentialSLPWrapper(seq_size_,
                                               static_cast<const TSLP&>(*this),
                                               roots_,
                                               diff_base_seq_,
                                               span_sums_,
                                               diff_base_sums_,
                                               samples_,
                                               sample_roots_pos_,
                                               samples_pos_,
                                               samples_pos_rank_,
                                               samples_pos_select_);
  }

  // The whole build, ready to store: every field bit-packed.
  void Compute(const sdsl::int_vector<>& da, uint32_t block_size);

  // Compute is split so the construct path can cache the bs-independent RePair
  // grammar and reuse it across all (bs,sf) cells:
  //  - BuildBaseGrammar: steps 1-2 (diff-encode + RePair into the TSLP base);
  //    sets seq_size_/diff_base_seq_; returns the top-level compact sequence.
  //  - RestoreBaseGrammar: install a cached base grammar + scalars (skips RePair).
  //  - FinishCompute: steps 3-6 (span sums + samples + field containers).
  std::vector<std::size_t> BuildBaseGrammar(const sdsl::int_vector<>& da);
  // t_symbol_limit: the largest symbol RePair takes (INT_MAX); smaller only in tests, to reach the dense path.
  std::vector<std::size_t> BuildBaseGrammar(const sdsl::int_vector<>& da, uint64_t t_symbol_limit);
  void RestoreBaseGrammar(const TSLP& base, std::size_t seq_size, uint64_t diff_base_seq);
  void FinishCompute(uint32_t block_size, const std::vector<std::size_t>& compact_seq);

  // Serialized in component order (see DiffSLPComponents in slp_components.h):
  // the grammar with its scalars, the roots, the span sums, and last the samples,
  // the only part that depends on the spacing.
  std::size_t serialize(std::ostream& out, sdsl::structure_tree_node* v = nullptr, const std::string& name = "") const;

  void load(std::istream& in);

  // The format cached before 2026-10, with the scalars after the samples. Read
  // only by the cache migration tool.
  void loadPre202610(std::istream& in);

  // Read only the grammar component: the base grammar and its scalars. A build
  // for a new spacing restarts from it instead of re-running RePair.
  void loadGrammarComponent(std::istream& in);

  // Bytes of the grammar component (the base grammar and its scalars).
  std::size_t GrammarComponentSize() const {
    return sdsl::size_in_bytes(static_cast<const TSLP&>(*this)) + sizeof(seq_size_) + sizeof(diff_base_seq_) +
           sizeof(diff_base_sums_);
  }

 private:
  TRoots roots_;
  TSpanSums span_sums_;
  TSamples samples_;
  TSampleRootsPos sample_roots_pos_;
  TBV samples_pos_;
  typename TBV::rank_1_type samples_pos_rank_;
  typename TBV::select_1_type samples_pos_select_;
  std::size_t seq_size_ = 0;
  uint64_t diff_base_seq_ = 0;
  uint64_t diff_base_sums_ = 0;
};

//~~~~~~~


template <typename TSLP, typename TRoots, typename TSpanSums, typename TSamples, typename TSampleRootsPos, typename TBV>
void DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>::Compute(const sdsl::int_vector<>& da,
                                                                                       uint32_t block_size) {
  auto compact_seq = BuildBaseGrammar(da);
  FinishCompute(block_size, compact_seq);
  // RePair fills the rules at 64 bits each; the other fields are packed as they are filled.
  auto bit_compress = [](auto& v) {
    if constexpr (std::is_same_v<std::decay_t<decltype(v)>, sdsl::int_vector<>>) sdsl::util::bit_compress(v);
  };
  static_cast<TSLP&>(*this) = TSLP(static_cast<const TSLP&>(*this), bit_compress, bit_compress);
}

// Steps 1-2: diff-encode the DA and RePair it into the TSLP base. bs-independent.
template <typename TSLP, typename TRoots, typename TSpanSums, typename TSamples, typename TSampleRootsPos, typename TBV>
std::vector<std::size_t>
DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>::BuildBaseGrammar(
    const sdsl::int_vector<>& da) {
  return BuildBaseGrammar(da, std::numeric_limits<int>::max());
}

template <typename TSLP, typename TRoots, typename TSpanSums, typename TSamples, typename TSampleRootsPos, typename TBV>
std::vector<std::size_t>
DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>::BuildBaseGrammar(
    const sdsl::int_vector<>& da, uint64_t t_symbol_limit) {
  const auto n = da.size();
  seq_size_ = n;

  // 1. The differences shifted to be non-negative: symbol[0] = da[0] + base, symbol[i] = da[i] - da[i-1] + base,
  //    base = diff_base_seq_ = -(least difference). Over a suffix array they reach about 2n.
  int64_t min_diff = 0;
  for (std::size_t i = 1; i < n; ++i)
    min_diff = std::min(min_diff, static_cast<int64_t>(da[i]) - static_cast<int64_t>(da[i - 1]));
  diff_base_seq_ = static_cast<uint64_t>(-min_diff);
  auto symbol = [&da, this](std::size_t i) -> uint64_t {
    return (i == 0 ? da[0] : da[i] - da[i - 1]) + diff_base_seq_;  // modulo 2^64, then non-negative
  };
  uint64_t max_symbol = 0;
  for (std::size_t i = 0; i < n; ++i)
    max_symbol = std::max(max_symbol, symbol(i));

  // 2. RePair into the TSLP base. RePair takes int symbols and numbers its rules after the largest one (at most
  //    n/2 rules), so the symbols and the rules must fit below t_symbol_limit (INT_MAX). When they do not, RePair
  //    runs over the ranks of the symbols among the distinct ones and the grammar is mapped back, terminals to
  //    their symbols and rules after the largest symbol: the grammar stored is the same kind either way. Only
  //    then, so the grammars of the collections that fit are unchanged.
  std::vector<std::size_t> compact_seq;
  std::vector<int> seq(n);
  if (max_symbol + 1 + n / 2 <= t_symbol_limit) {
    for (std::size_t i = 0; i < n; ++i)
      seq[i] = static_cast<int>(symbol(i));
    grammar::RePairEncoder<false> encoder;
    auto wrapper = grammar::BuildSLPWrapper(static_cast<TSLP&>(*this));
    auto report_c_seq = [&compact_seq](const auto& v) { compact_seq.emplace_back(v); };
    encoder.Encode(seq.begin(), seq.end(), wrapper, report_c_seq);
    return compact_seq;
  }

  std::vector<uint64_t> symbols(n);
  for (std::size_t i = 0; i < n; ++i)
    symbols[i] = symbol(i);
  std::sort(symbols.begin(), symbols.end());
  symbols.erase(std::unique(symbols.begin(), symbols.end()), symbols.end());
  symbols.shrink_to_fit();
  const uint64_t sigma = symbols.size();  // ranks 0..sigma-1, RePair's rules from sigma on
  if (sigma + n / 2 > t_symbol_limit)
    throw std::length_error("DifferentialSLP: more distinct differences than RePair's int symbols hold");
  for (std::size_t i = 0; i < n; ++i)
    seq[i] = static_cast<int>(std::lower_bound(symbols.begin(), symbols.end(), symbol(i)) - symbols.begin());

  auto& slp = static_cast<TSLP&>(*this);
  auto to_var = [&symbols, sigma, max_symbol](int t_var) -> uint64_t {
    const auto v = static_cast<uint64_t>(t_var);
    return v < sigma ? symbols[v] : v - sigma + max_symbol + 1;
  };
  struct MapBack {
    TSLP& slp;
    const decltype(to_var)& map;
    uint64_t max_symbol;
    void operator()(int /*sigma*/) { slp.Reset(max_symbol); }
    void operator()(int t_left, int t_right, int t_length) { slp.AddRule(map(t_left), map(t_right), t_length); }
  } wrapper{slp, to_var, max_symbol};
  auto report_c_seq = [&compact_seq, &to_var](const auto& v) { compact_seq.emplace_back(to_var(v)); };
  grammar::RePairEncoder<false> encoder;
  encoder.Encode(seq.begin(), seq.end(), wrapper, report_c_seq);
  return compact_seq;
}

// Install a cached base grammar + scalars instead of re-running RePair.
template <typename TSLP, typename TRoots, typename TSpanSums, typename TSamples, typename TSampleRootsPos, typename TBV>
void DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>::RestoreBaseGrammar(
    const TSLP& base, std::size_t seq_size, uint64_t diff_base_seq) {
  static_cast<TSLP&>(*this) = base;
  seq_size_ = seq_size;
  diff_base_seq_ = diff_base_seq;
}

// Steps 3-6: span sums + samples + field containers, from the base + compact_seq.
template <typename TSLP, typename TRoots, typename TSpanSums, typename TSamples, typename TSampleRootsPos, typename TBV>
void DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>::FinishCompute(
    uint32_t block_size, const std::vector<std::size_t>& compact_seq) {
  const auto n = seq_size_;

  // Populate any cached SpanLength data that adapter TSLPs need (no-op by default).
  // Must run before ComputeSamplesOnCompactSequence, which reads SpanLength on roots.
  PopulateRootSpanLengths(static_cast<TSLP&>(*this), compact_seq);

  // 3. Compute span sums for non-terminals; ComputeSpanSums returns {min, max} of raw cover sums
  const auto& tslp = static_cast<const TSLP&>(*this);
  std::vector<uint64_t> raw_span_sums;
  auto report_span_sum = [&raw_span_sums](auto /*var*/, auto sum) {
    raw_span_sums.emplace_back(static_cast<uint64_t>(sum));
  };
  // A grammar with no rules (a sequence RePair cannot shorten) has no span sums,
  // and grammar::ComputeSpanSums would dereference the end of an empty range for
  // their minimum, so skip it. Only tiny inputs get here: the random differential
  // test's collections did, at 700 of them.
  int64_t min_ss = 0;
  if (tslp.GetRules().size() / 2 > 0)
    min_ss = grammar::ComputeSpanSums(tslp, diff_base_seq_, report_span_sum).first;
  diff_base_sums_ = (min_ss < 0) ? static_cast<uint64_t>(-min_ss) : 0;

  // 4. Compute samples at block_size granularity
  const auto sigma = tslp.Sigma();
  const auto dbs_seq = diff_base_seq_;
  const auto dbs = diff_base_sums_;
  auto get_span_sum = [&tslp, &raw_span_sums, sigma, dbs_seq, dbs](auto var) -> int64_t {
    return tslp.IsTerminal(var) ? (static_cast<int64_t>(var) - static_cast<int64_t>(dbs_seq))
                                : (static_cast<int64_t>(raw_span_sums[var - sigma - 1]) - static_cast<int64_t>(dbs));
  };

  sdsl::bit_vector tmp_sample_pos(n, 0);
  std::vector<int64_t> tmp_samples;
  std::vector<std::size_t> tmp_roots_pos;
  auto report_sample = [&tmp_sample_pos, &tmp_samples, &tmp_roots_pos, n](auto pos, auto sum, auto root_idx) {
    if (pos < n)
      tmp_sample_pos[pos] = 1;
    tmp_samples.emplace_back(static_cast<int64_t>(sum));
    tmp_roots_pos.emplace_back(static_cast<std::size_t>(root_idx));
  };
  grammar::ComputeSamplesOnCompactSequence(compact_seq, tslp, get_span_sum, block_size, report_sample);

  // 5. Fill per-field int-vector containers. Built via a temporary sdsl::int_vector<>
  //    so compressed TSLP-side containers (enc_vector / dac_vector / vlc_vector) can be
  //    constructed from a range; for sdsl::int_vector<> the final ctor is an identity copy.
  auto fill_iv = [](auto& iv, const auto& vec) {
    using IV = std::decay_t<decltype(iv)>;
    sdsl::int_vector<> tmp(vec.size(), 0, 64);
    for (std::size_t i = 0; i < vec.size(); ++i)
      tmp[i] = static_cast<uint64_t>(vec[i]);
    sdsl::util::bit_compress(tmp);
    iv = IV(tmp);
  };

  fill_iv(roots_, compact_seq);
  fill_iv(span_sums_, raw_span_sums);
  fill_iv(samples_, tmp_samples);
  fill_iv(sample_roots_pos_, tmp_roots_pos);

  samples_pos_ = TBV(tmp_sample_pos);
  samples_pos_rank_ = typename TBV::rank_1_type(&samples_pos_);
  samples_pos_select_ = typename TBV::select_1_type(&samples_pos_);
}

//~~~~~~~


template <typename TSLP, typename TRoots, typename TSpanSums, typename TSamples, typename TSampleRootsPos, typename TBV>
std::size_t DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>::serialize(
    std::ostream& out,
    sdsl::structure_tree_node* v,
    const std::string& name) const {
  std::size_t written = 0;
  written += TSLP::serialize(out);
  written += sdsl::serialize(seq_size_, out);
  written += sdsl::serialize(diff_base_seq_, out);
  written += sdsl::serialize(diff_base_sums_, out);
  written += sdsl::serialize(roots_, out);
  written += sdsl::serialize(span_sums_, out);
  written += sdsl::serialize(samples_, out);
  written += sdsl::serialize(sample_roots_pos_, out);
  written += samples_pos_.serialize(out);
  // samples_pos_rank_ and samples_pos_select_ not serialized — rebuilt in load()
  return written;
}

//~~~~~~~


template <typename TSLP, typename TRoots, typename TSpanSums, typename TSamples, typename TSampleRootsPos, typename TBV>
void DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>::load(std::istream& in) {
  loadGrammarComponent(in);
  sdsl::load(roots_, in);
  sdsl::load(span_sums_, in);
  sdsl::load(samples_, in);
  sdsl::load(sample_roots_pos_, in);
  samples_pos_.load(in);
  samples_pos_rank_ = typename TBV::rank_1_type(&samples_pos_);
  samples_pos_select_ = typename TBV::select_1_type(&samples_pos_);
}

template <typename TSLP, typename TRoots, typename TSpanSums, typename TSamples, typename TSampleRootsPos, typename TBV>
void DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>::loadGrammarComponent(std::istream& in) {
  TSLP::load(in);
  sdsl::load(seq_size_, in);
  sdsl::load(diff_base_seq_, in);
  sdsl::load(diff_base_sums_, in);
}

template <typename TSLP, typename TRoots, typename TSpanSums, typename TSamples, typename TSampleRootsPos, typename TBV>
void DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>::loadPre202610(std::istream& in) {
  TSLP::load(in);
  sdsl::load(roots_, in);
  sdsl::load(span_sums_, in);
  sdsl::load(samples_, in);
  sdsl::load(sample_roots_pos_, in);
  samples_pos_.load(in);
  samples_pos_rank_ = typename TBV::rank_1_type(&samples_pos_);
  samples_pos_select_ = typename TBV::select_1_type(&samples_pos_);
  sdsl::load(seq_size_, in);
  sdsl::load(diff_base_seq_, in);
  sdsl::load(diff_base_sums_, in);
}

//~~~~~~~


// Per-field size breakdown for benchmark reporting.
template <typename TSLP,
          typename TRoots,
          typename TSpanSums,
          typename TSamples,
          typename TSampleRootsPos,
          typename TBV>
void collectSizes(SizeReport& out,
                  const DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>& slp,
                  const std::string& prefix = "") {
  append(out, prefix + "base_slp", sdsl::size_in_bytes(static_cast<const TSLP&>(slp)));
  append(out, prefix + "roots", sdsl::size_in_bytes(slp.GetRoots()));
  append(out, prefix + "span_sums", sdsl::size_in_bytes(slp.GetSpanSums()));
  append(out, prefix + "samples", sdsl::size_in_bytes(slp.GetSamples()));
  append(out, prefix + "sample_roots_pos", sdsl::size_in_bytes(slp.GetSampleRootsPos()));
  append(out, prefix + "samples_pos", sdsl::size_in_bytes(slp.GetSamplesPos()));
}

//~~~~~~~


// ExpandSLP overload: more specific than the template in slp_tools.h, selected by overload resolution.
// Converts from exclusive-ep (ExpandSLP convention) to inclusive-ep (grammar::ExpandDifferentialSLP convention).
template <typename TSLP,
          typename TRoots,
          typename TSpanSums,
          typename TSamples,
          typename TSampleRootsPos,
          typename TBV,
          typename Report>
void ExpandSLP(const DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>& slp,
               std::size_t bp,
               std::size_t ep,
               Report& report) {
  if (bp >= ep)
    return;
  auto wrapper = slp.MakeWrapper();
  grammar::ExpandDifferentialSLP(wrapper, bp, ep - 1, report);
}

//~~~~~~~

// In-order expansion of [bp, ep) that stops as soon as the report returns false
// (see ExpandSLPUntil in slp_tools.h for why the RMQ cores need it). This is
// grammar::ExpandDifferentialSLP with a stop: the same sample jump, the same
// skipping by span lengths, and the same running sum of differences. It lives
// here rather than in the grammar library, which dret takes from a pinned branch.
namespace internal {

template <typename TDiff, typename Report>
bool DiffUntilFromLeft(const TDiff& slp, std::size_t var, std::size_t& length, Report& report) {
  if (slp.IsTerminal(var)) {
    --length;
    return report(var);
  }
  const auto& children = slp[var];
  if (!DiffUntilFromLeft(slp, children.first, length, report))
    return false;
  if (0 < length)
    return DiffUntilFromLeft(slp, children.second, length, report);
  return true;
}

// Skips the first sp terminals of var by span lengths, then reports up to length.
template <typename TDiff, typename Report, typename Skip>
bool DiffUntilFromLeft(const TDiff& slp, std::size_t var, std::size_t& sp, std::size_t& length, Report& report,
                       const Skip& skip) {
  const auto& children = slp[var];
  const auto left_len = slp.SpanLength(children.first);
  if (sp < left_len) {
    if (!DiffUntilFromLeft(slp, children.first, sp, length, report, skip))
      return false;
  } else {
    skip(children.first);
    sp -= left_len;
  }

  if (0 < sp)
    return DiffUntilFromLeft(slp, children.second, sp, length, report, skip);
  if (0 < length)
    return DiffUntilFromLeft(slp, children.second, length, report);
  return true;
}

}  // namespace internal

template <typename TSLP,
          typename TRoots,
          typename TSpanSums,
          typename TSamples,
          typename TSampleRootsPos,
          typename TBV,
          typename Report>
void ExpandSLPUntil(const DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>& dslp,
                    std::size_t bp,
                    std::size_t ep,
                    Report& t_report) {
  if (bp >= ep)
    return;
  const auto slp = dslp.MakeWrapper();

  const auto sample = slp.Sample(bp);
  auto idx_root = slp.SampleFirstRoot(sample);
  std::size_t sp = bp - slp.SamplePosition(sample);
  std::size_t length = ep - bp;

  auto sum = slp.SampleValue(sample);
  const auto diff_base = slp.DifferentialBase();
  auto report = [&t_report, &sum, &diff_base](const auto& terminal) {
    sum += terminal - diff_base;
    return t_report(sum);
  };
  const auto skip = [&sum, &slp](const auto var) { sum += slp.SpanSum(var); };

  std::size_t root;
  std::size_t span_length;
  while (root = slp.Root(idx_root), (span_length = slp.SpanLength(root)) <= sp) {
    skip(root);
    sp -= span_length;
    ++idx_root;
  }
  if (0 < sp) {
    if (!internal::DiffUntilFromLeft(slp, root, sp, length, report, skip))
      return;
    ++idx_root;
  }
  while (0 < length) {
    if (!internal::DiffUntilFromLeft(slp, slp.Root(idx_root), length, report))
      return;
    ++idx_root;
  }
}

//~~~~~~~


// Cache components of a differential SLP sampled every t_spacing positions, in
// the order it serializes them. Only the samples depend on the spacing; the
// grammar (with its scalars), the roots and the span sums are shared by every
// spacing, by GCDA-differential and by the RMQ/PDL differential backends.
template <typename TSLP, typename TRoots, typename TSpanSums, typename TSamples, typename TSampleRootsPos, typename TBV>
std::vector<Component> CacheComponents(
    const DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>& t_dslp,
    const JSON& t_keys,
    uint32_t t_spacing) {
  using namespace conf;
  const auto grammar = t_dslp.GrammarComponentSize();
  const auto roots = SerializedSize(t_dslp.GetRoots());
  const auto sums = SerializedSize(t_dslp.GetSpanSums());
  return {
      {t_keys[kDaDiffGrammar].get<std::string>(), TypeHash<TSLP>(), grammar},
      {t_keys[kDaDiffRoots].get<std::string>(), TypeHash<TRoots>(), roots},
      {t_keys[kDaDiffSpanSums].get<std::string>(), TypeHash<TSpanSums>(), sums},
      {PrefixedKey(t_keys, kSpc, t_keys[kDaDiffSamples].get<std::string>(), t_spacing),
       TypeHash<std::tuple<TSamples, TSampleRootsPos, TBV>>(), SerializedSize(t_dslp) - grammar - roots - sums},
  };
}

// The roots as a bit-compressed int_vector: the top-level sequence a build for a
// new spacing restarts from. It is the roots component of the int_vector
// variants, and the other container variants store it too.
inline Component DiffRootsSeqComponent(const JSON& t_keys) {
  return {t_keys[conf::kDaDiffRoots].get<std::string>(), TypeHash<sdsl::int_vector<>>()};
}

// Install the spacing-independent part of a differential SLP into `work`: from
// the cached grammar component and roots sequence if present, else by RePair.
// Returns the top-level sequence FinishCompute needs.
template <typename TDiff>
std::vector<std::size_t> LoadOrBuildDiffGrammar(TDiff& work, const sdsl::int_vector<>& da, Config& t_config) {
  using TSLP = typename TDiff::BaseSLP;
  const Component grammar{t_config.keys[conf::kDaDiffGrammar].get<std::string>(), TypeHash<TSLP>()};
  const auto roots = DiffRootsSeqComponent(t_config.keys);
  if (ComponentsExist({grammar, roots}, t_config)) {
    std::ifstream in(ComponentFile(grammar, t_config), std::ios::binary);
    work.loadGrammarComponent(in);
    sdsl::int_vector<> seq;
    sdsl::load_from_file(seq, ComponentFile(roots, t_config));
    return {seq.begin(), seq.end()};
  }
  return work.BuildBaseGrammar(da);
}

// Store the roots sequence (see DiffRootsSeqComponent) unless present. Built
// the way FinishCompute fills an int_vector container, so it is byte-identical
// to the roots component of the int_vector variants.
inline void StoreDiffRootsSeq(const std::vector<std::size_t>& t_seq, const Config& t_config) {
  const auto roots = DiffRootsSeqComponent(t_config.keys);
  if (std::filesystem::exists(ComponentFile(roots, t_config))) return;
  sdsl::int_vector<> seq(t_seq.size(), 0, 64);
  for (std::size_t i = 0; i < t_seq.size(); ++i) seq[i] = t_seq[i];
  sdsl::util::bit_compress(seq);
  StoreComponents(seq, {{roots.key, roots.type, SerializedSize(seq)}}, t_config);
}

template <typename TSLP, typename TRoots, typename TSpanSums, typename TSamples, typename TSampleRootsPos, typename TBV>
void construct(DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>& t_dslp,
               Config& t_config,
               uint32_t t_spacing) {
  using namespace conf;
  using DSLP = DifferentialSLP<TSLP, TRoots, TSpanSums, TSamples, TSampleRootsPos, TBV>;

  sdsl::int_vector<> da;
  sdsl::load_from_cache(da, t_config.keys[kDA].get<std::string>(), t_config, true);

  // Restart from the cached grammar when there is one (RePair takes hours on
  // some document arrays), then sample at this spacing. Convert into t_dslp to
  // bit-compress the base (per-field containers are already compressed).
  DSLP tmp;
  auto compact_seq = LoadOrBuildDiffGrammar(tmp, da, t_config);
  tmp.FinishCompute(t_spacing, compact_seq);
  auto bit_compress = [](auto& v) {
    if constexpr (std::is_same_v<std::decay_t<decltype(v)>, sdsl::int_vector<>>)
      sdsl::util::bit_compress(v);
  };
  t_dslp = DSLP(tmp, bit_compress, bit_compress);

  StoreComponents(t_dslp, CacheComponents(t_dslp, t_config.keys, t_spacing), t_config);
  StoreDiffRootsSeq(compact_seq, t_config);
}

}  // namespace dret
