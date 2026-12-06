//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/6/26.
//
// Expansion of one grammar symbol straight into a report, for the Re-Pair-compressed document lists
// (separated_rp_lists.h, and GCDA's sets through doc_list/node_sets.h): no vector is built for the
// span, unlike TSLP::Span.
//

#pragma once

#include <cstddef>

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

}  // namespace dret
