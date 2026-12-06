//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 11/29/26.
//
// Re-Pair-compressed lists with unique separators: a sequence of integer lists (the document lists of
// the sampled nodes) stored as one Re-Pair grammar over their concatenation, with a distinct separator
// after each list. A pair that contains a separator occurs once and Re-Pair only replaces pairs that
// occur at least twice, so no rule spans two lists and each list is a contiguous run of the final
// sequence. The separators are then dropped and the nonterminals renumbered, so they cost nothing in
// the stored grammar; the start of each list in the sequence is an Elias-Fano bitvector (sd_vector).
//
// grammar::GCChunks, the other Re-Pair codec, runs Re-Pair on the bare concatenation: its rules may span
// a list boundary, and each list then stores its own cover of the symbols that cross its ends (more
// rules, wasted on pairs across boundaries, and more symbols), with the starts as a bit-packed array.
//

#pragma once

#include <algorithm>
#include <climits>
#include <cstdint>
#include <iterator>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <sdsl/int_vector.hpp>
#include <sdsl/io.hpp>
#include <sdsl/sd_vector.hpp>
#include <sdsl/structure_tree.hpp>
#include <sdsl/util.hpp>

#include <grammar/re_pair.h>
#include <grammar/slp.h>
#include <grammar/slp_helper.h>

#include "dret/slp/rule_expansion.h"

namespace dret {

template <typename TSLP = grammar::BasicSLP<sdsl::int_vector<>>,
          typename TSeq = sdsl::int_vector<>,
          typename TStarts = sdsl::sd_vector<>>
class SeparatedRePairLists {
 public:
  using size_type = std::size_t;

  // No lists: the starts hold the single end position 0, so size() and the bitvector agree.
  SeparatedRePairLists() : starts_(NoStarts()) { select_.set_vector(&starts_); }

  // t_lists: a grammar::Chunks of the lists, 1-based. Every list must be non-empty (the starts are
  // strictly increasing in the Elias-Fano bitvector); a sampled node always lists some document.
  template <typename TLists>
  explicit SeparatedRePairLists(const TLists& t_lists) {
    Build(t_lists);
  }

  SeparatedRePairLists(const SeparatedRePairLists& t_other)
      : n_lists_(t_other.n_lists_), slp_(t_other.slp_), seq_(t_other.seq_), starts_(t_other.starts_) {
    select_.set_vector(&starts_);
  }

  SeparatedRePairLists(SeparatedRePairLists&& t_other) noexcept
      : n_lists_(t_other.n_lists_),
        slp_(std::move(t_other.slp_)),
        seq_(std::move(t_other.seq_)),
        starts_(std::move(t_other.starts_)) {
    select_.set_vector(&starts_);
  }

  SeparatedRePairLists& operator=(const SeparatedRePairLists& t_other) {
    if (this != &t_other) {
      n_lists_ = t_other.n_lists_;
      slp_ = t_other.slp_;
      seq_ = t_other.seq_;
      starts_ = t_other.starts_;
      select_.set_vector(&starts_);
    }
    return *this;
  }

  SeparatedRePairLists& operator=(SeparatedRePairLists&& t_other) noexcept {
    n_lists_ = t_other.n_lists_;
    slp_ = std::move(t_other.slp_);
    seq_ = std::move(t_other.seq_);
    starts_ = std::move(t_other.starts_);
    select_.set_vector(&starts_);
    return *this;
  }

  // Number of lists.
  size_type size() const { return n_lists_; }

  // The i-th list (1-based, as grammar::Chunks and grammar::GCChunks), expanded.
  std::vector<uint32_t> operator[](size_type t_i) const {
    std::vector<uint32_t> list;
    const auto end = select_(t_i + 1);
    for (auto k = select_(t_i); k < end; ++k) slp_.Span(seq_[k], std::back_inserter(list));
    return list;
  }

  // t_report(d) for every document of the i-th list, in operator[]'s order, without building the list:
  // each symbol expanded straight into the report.
  template <typename TReport>
  void ForEach(size_type t_i, TReport& t_report) const {
    const auto end = select_(t_i + 1);
    for (auto k = select_(t_i); k < end; ++k) ExpandSymbol(slp_, seq_[k], t_report);
  }

  // ForEach without the rules already expanded in t_rules's query (rule_expansion.h): a document of a
  // skipped rule was reported then, so with set semantics the lists read in one query still give every
  // document.
  template <typename TReport>
  void ForEach(size_type t_i, ExpandedRules& t_rules, TReport& t_report) const {
    t_rules.Fit(slp_.Variables() + 1);
    const auto end = select_(t_i + 1);
    for (auto k = select_(t_i); k < end; ++k) ExpandSymbolOnce(slp_, seq_[k], t_rules, t_report);
  }

  const TSLP& GetSLP() const { return slp_; }

  const TSeq& GetSequence() const { return seq_; }

  const TStarts& GetStarts() const { return starts_; }

  bool operator==(const SeparatedRePairLists& t_other) const {
    return n_lists_ == t_other.n_lists_ && slp_ == t_other.slp_ && seq_ == t_other.seq_ && starts_ == t_other.starts_;
  }

  size_type serialize(std::ostream& out, sdsl::structure_tree_node* v = nullptr, const std::string& name = "") const {
    auto* child = sdsl::structure_tree::add_child(v, name, sdsl::util::class_name(*this));
    size_type written = 0;
    written += sdsl::write_member(n_lists_, out, child, "n_lists");
    written += slp_.serialize(out, child, "rules");
    written += seq_.serialize(out, child, "sequence");
    written += starts_.serialize(out, child, "starts");
    sdsl::structure_tree::add_size(child, written);
    return written;
  }

  void load(std::istream& in) {
    sdsl::read_member(n_lists_, in);
    slp_.load(in);
    seq_.load(in);
    starts_.load(in);
    select_.set_vector(&starts_);
  }

 private:
  // sd_vector's iterator constructor finds is_sorted by ADL only, so it takes vector iterators, not pointers.
  static TStarts NoStarts() {
    const std::vector<uint64_t> end{0};
    return TStarts(end.begin(), end.end());
  }

  template <typename TLists>
  void Build(const TLists& t_lists) {
    const uint64_t n = t_lists.size();
    if (n == 0) {
      *this = SeparatedRePairLists();
      return;
    }
    uint64_t max_value = 0;
    for (auto v : t_lists.GetObjects()) max_value = std::max<uint64_t>(max_value, v);
    // Re-Pair works on int symbols (the separators max_value + 1 .. max_value + n, then the rules) and
    // an int length, so the text and the final sequence fit 32 bits.
    if (max_value + n >= static_cast<uint64_t>(INT_MAX) / 2)
      throw std::length_error("SeparatedRePairLists: values plus separators exceed Re-Pair's int symbols");
    if (t_lists.GetObjects().size() + n >= static_cast<uint64_t>(INT_MAX))
      throw std::length_error("SeparatedRePairLists: the lists plus separators exceed Re-Pair's int length");

    std::vector<uint32_t> text;
    text.reserve(t_lists.GetObjects().size() + n);
    for (uint64_t i = 1; i <= n; ++i) {
      const auto list = t_lists[i];
      if (list.begin() == list.end())
        throw std::invalid_argument("SeparatedRePairLists: list " + std::to_string(i) + " is empty");
      text.insert(text.end(), list.begin(), list.end());
      text.push_back(max_value + i);
    }

    grammar::SLP<> encoded;
    std::vector<uint32_t> cseq;
    {
      auto wrapper = grammar::BuildSLPWrapper(encoded);
      auto report = [&cseq](auto v) { cseq.push_back(v); };
      grammar::RePairEncoder<false> encoder;
      encoder.Encode(text.begin(), text.end(), wrapper, report);
    }

    const uint64_t first_sep = max_value + 1, last_sep = max_value + n;
    if (encoded.Sigma() != last_sep)
      throw std::logic_error("SeparatedRePairLists: Re-Pair's alphabet does not end at the last separator");
    auto is_sep = [&](uint64_t v) { return first_sep <= v && v <= last_sep; };
    // Terminals keep their values; nonterminal last_sep + k becomes max_value + k.
    auto renumber = [&](uint64_t v) -> uint64_t {
      if (is_sep(v)) throw std::logic_error("SeparatedRePairLists: a rule contains a separator");
      return v < first_sep ? v : v - n;
    };

    grammar::BasicSLP<> rules(max_value);
    const auto& r = encoded.GetRules();
    for (std::size_t k = 0; k + 1 < r.size(); k += 2) rules.AddRule(renumber(r[k]), renumber(r[k + 1]));

    uint64_t len = 0;
    for (auto v : cseq) len += !is_sep(v);
    seq_ = TSeq(len, 0, 64);
    std::vector<uint64_t> starts;
    starts.reserve(n + 1);
    starts.push_back(0);
    uint64_t k = 0;
    for (auto v : cseq) {
      if (is_sep(v)) {
        starts.push_back(k);
      } else {
        seq_[k++] = renumber(v);
      }
    }
    if (starts.size() != n + 1)
      throw std::logic_error("SeparatedRePairLists: a separator is missing from the sequence");

    sdsl::util::bit_compress(seq_);
    auto bit_compress = [](auto& t_v) {
      if constexpr (std::is_same_v<std::decay_t<decltype(t_v)>, sdsl::int_vector<>>) sdsl::util::bit_compress(t_v);
    };
    slp_ = TSLP(rules, bit_compress);
    starts_ = TStarts(starts.begin(), starts.end());
    select_.set_vector(&starts_);
    n_lists_ = n;
  }

  uint64_t n_lists_ = 0;
  TSLP slp_;
  TSeq seq_;
  TStarts starts_;  // n + 1 ones: the start of each list in seq_, then its length
  typename TStarts::select_1_type select_;
};

template <typename T>
inline constexpr bool kIsSeparatedRePairLists = false;

template <typename... Ts>
inline constexpr bool kIsSeparatedRePairLists<SeparatedRePairLists<Ts...>> = true;

}  // namespace dret
