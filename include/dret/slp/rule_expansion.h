//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/6/26.
//
// Expansion of one grammar symbol straight into a report, for the Re-Pair-compressed document lists
// (separated_rp_lists.h, and GCDA's sets through doc_list/node_sets.h): no vector is built for the
// span, unlike TSLP::Span.
//
// A query that reads several lists only needs each document once, and the lists of neighbouring
// nodes share rules. ExpandSymbolOnce skips a rule already expanded in the same query (ExpandedRules):
// its documents were all reported then. Only for reports with set semantics (listing reads stored
// lists through the sink's Listed; a frequency sink refuses them).
//

#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace dret {

// t_report(d) for every terminal d of t_var's span, left to right, as TSLP::Span gives them: the left
// child recursively, the right child by the loop.
template <typename TSLP, typename TVar, typename TReport>
void ExpandSymbol(const TSLP& t_slp, TVar t_var, TReport& t_report) {
  while (!t_slp.IsTerminal(t_var)) {
    const auto children = t_slp[t_var];
    ExpandSymbol(t_slp, children.first, t_report);
    t_var = children.second;
  }
  t_report(static_cast<std::size_t>(t_var));
}

// The rules expanded so far in one query: a stamp per variable, set to the query's epoch, so a new
// query clears nothing. Sized by the largest grammar it has served (Fit).
class ExpandedRules {
 public:
  // Starts a query: no rule is marked.
  void NewQuery() {
    if (++epoch_ == 0) {  // the epoch wrapped: old stamps could match again
      std::fill(stamp_.begin(), stamp_.end(), 0u);
      epoch_ = 1;
    }
  }

  // Room for the variables [0, t_n_vars).
  void Fit(std::size_t t_n_vars) {
    if (stamp_.size() < t_n_vars) stamp_.resize(t_n_vars, 0u);
  }

  // True the first time t_var is met in this query, and marks it.
  bool First(std::size_t t_var) {
    if (stamp_[t_var] == epoch_) return false;
    stamp_[t_var] = epoch_;
    return true;
  }

 private:
  std::vector<uint32_t> stamp_;
  uint32_t epoch_ = 1;
};

// ExpandSymbol, without the rules t_rules has already met in this query (their documents were reported
// then). t_rules must fit t_slp's variables.
template <typename TSLP, typename TVar, typename TReport>
void ExpandSymbolOnce(const TSLP& t_slp, TVar t_var, ExpandedRules& t_rules, TReport& t_report) {
  while (!t_slp.IsTerminal(t_var)) {
    if (!t_rules.First(t_var)) return;
    const auto children = t_slp[t_var];
    ExpandSymbolOnce(t_slp, children.first, t_rules, t_report);
    t_var = children.second;
  }
  t_report(static_cast<std::size_t>(t_var));
}

}  // namespace dret
