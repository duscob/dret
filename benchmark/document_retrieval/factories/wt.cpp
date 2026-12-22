//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/22/26.
//
// The wavelet tree on the document array alone (dret/doc_freq/wavelet_core.h): it lists the documents and
// computes their frequencies.
//

#include <vector>

#include "sr-index/r_index.h"

#include "dret/doc_freq/wavelet_core.h"

#include "cells.h"
#include "names.h"

namespace bench::factories {

std::vector<Cell> Cells(const spec::WTSweep& /*t_sweep*/) {
  using Count = sri::RIndexCount<Storage, dret::Alphabet<>>;
  // No rebuild: the tree is shared with the indexes that use its rank.
  return {{.name = names::KeyedName("WT", {{"get-doc", "wt-da"}}),
           .make = MakeOf<dret::freq::DocFreqIdxWT<Storage, dret::Alphabet<>, Count>>()}};
}

}  // namespace bench::factories
