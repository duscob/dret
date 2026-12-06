//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/6/26.
//
// The documents of a sampled node's stored list, for GCDA's samplers (doc_list_gcda.h,
// doc_list_gcda_backend.h).
//
// A Re-Pair-compressed list (SeparatedRePairLists, grammar::GCChunks with expansion) gives a list
// through operator[] as a new std::vector, filled symbol by symbol and then read again by the caller:
// an allocation per node and two passes per document. ForEachInSet expands the list's symbols straight
// into the report instead (the set's own ForEach, or the symbols of a GCChunks list), left to right as
// operator[] does, so the documents and their order are the same. Other set types are read through
// operator[] as before.
//

#pragma once

#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <vector>

#include "dret/slp/rule_expansion.h"

namespace dret {

namespace internal {

// A set type whose lists are Re-Pair symbols over its grammar, expanded by operator[] into a vector.
template <typename TSets>
concept ExpandedGrammarSets = requires(const TSets& t_sets, std::size_t t_i) {
  t_sets.GetSLP();
  t_sets.GetChunks()[t_i];
  requires std::is_same_v<std::remove_cvref_t<decltype(t_sets[t_i])>, std::vector<uint32_t>>;
};

}  // namespace internal

// t_report(d) for every document of list t_i of t_sets.
template <typename TSets, typename TReport>
void ForEachInSet(const TSets& t_sets, std::size_t t_i, TReport& t_report) {
  if constexpr (requires { t_sets.ForEach(t_i, t_report); }) {
    t_sets.ForEach(t_i, t_report);
  } else if constexpr (internal::ExpandedGrammarSets<TSets>) {
    const auto& slp = t_sets.GetSLP();
    const auto chunk = t_sets.GetChunks()[t_i];
    for (auto it = chunk.begin(); it != chunk.end(); ++it) ExpandSymbol(slp, *it, t_report);
  } else {
    for (const auto& d : t_sets[t_i]) t_report(static_cast<std::size_t>(d));
  }
}

}  // namespace dret
