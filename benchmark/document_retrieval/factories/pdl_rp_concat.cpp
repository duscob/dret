//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/1/26.
//
// The indexes of the PDL cells with Re-Pair stored sets over their bare concatenation (codec rp-concat),
// compiled on their own (see cells.h).
//

#include "pdl.h"

namespace bench::factories::pdl {

MakeIndex MakeRPConcat(const Params& t_params) {
  return ByGetDoc<IdxRPConcat>(t_params);
}

}  // namespace bench::factories::pdl
