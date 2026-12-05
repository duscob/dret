//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 11/25/26.
//
// The cells of GCDA over a document-array backend: the sampled tree and node lists of the (block
// size, storing factor) cell, the ends of a range expanded by the backend (DA, SA-Phi, RLCSA, or the
// RLZ-compressed or run-length DA, one cell per parse) instead of the grammar.
//

#include <stdexcept>
#include <string>
#include <vector>

#include "dret/backend/da.h"
#include "dret/backend/rlcsa.h"
#include "dret/backend/rlz_da.h"
#include "dret/backend/sa_phi.h"
#include "dret/doc_list/doc_list_gcda_backend.h"

#include "cells.h"
#include "gcda.h"
#include "names.h"
#include "rlz.h"

namespace bench::factories {

namespace {

using namespace bench::axes;

template <typename TGetDocs, typename TSets>
using Idx = dret::gcda::
    DocListIdxGCDABackend<Storage, dret::Alphabet<>, sri::RIndexCount<Storage, dret::Alphabet<>>, TGetDocs, TSets>;

// The index over a backend made as TGetDocs(storage, t_args...).
template <typename TIndex, typename TGetDocs, typename... TArgs>
MakeIndex OverBackend(std::uint32_t t_bs, float t_sf, TArgs... t_args) {
  return MakeBy<TIndex>([=](Storage t_storage) {
    return std::make_shared<TIndex>(t_storage, TGetDocs(t_storage, t_args...), t_bs, t_sf);
  });
}

template <typename TSets>
MakeIndex Make(GetDocEnum t_get_doc, std::uint32_t t_bs, float t_sf, const dret::rlz::Params& t_rlz) {
  constexpr auto kW = dret::Alphabet<>::int_width;
  switch (t_get_doc) {
    case GetDocEnum::RLZ:
    case GetDocEnum::RLE: {
      using TGD = dret::backend::RlzDA<Storage, kW>;
      return OverBackend<Idx<TGD, TSets>, TGD>(t_bs, t_sf, t_rlz);
    }
    case GetDocEnum::SAPhiR:
      return MakeOf<Idx<dret::backend::SAPhi<Storage, kW>, TSets>>(t_bs, t_sf);
    case GetDocEnum::RLCSA:
      return MakeOf<Idx<dret::backend::RLCSA<Storage, kW>, TSets>>(t_bs, t_sf);
    case GetDocEnum::DA:
      return MakeOf<Idx<dret::backend::PlainDA<Storage, kW>, TSets>>(t_bs, t_sf);
    default:
      throw std::invalid_argument("gcda_backend: get_doc must be da, sa_phi_r, rlcsa, rlz or rle");
  }
}

MakeIndex Make(GetDocEnum t_get_doc,
               GCDASetsCodec t_sets,
               std::uint32_t t_bs,
               float t_sf,
               const dret::rlz::Params& t_rlz) {
  switch (t_sets) {
    case GCDASetsCodec::Plain:
      return Make<gcda::Sets_Plain>(t_get_doc, t_bs, t_sf, t_rlz);
    case GCDASetsCodec::RPConcat:
      return Make<gcda::Sets_RPConcat>(t_get_doc, t_bs, t_sf, t_rlz);
    case GCDASetsCodec::RP:
    default:
      return Make<gcda::Sets_RP>(t_get_doc, t_bs, t_sf, t_rlz);
  }
}

}  // namespace

std::vector<Cell> Cells(const spec::GCDABackendSweep& t_sweep) {
  using namespace bench::names;
  std::vector<Cell> cells;
  for (auto gd : t_sweep.get_doc) {
    for (const auto& rp : rlz::ParsesOf(gd, t_sweep.rlz))
      for (auto sets : t_sweep.sets)
        for (auto bs : t_sweep.block_size)
          for (auto sf : t_sweep.storing_factor) {
            KV kv{{"tree", "sampled"}, {"get-doc", GetDocValue(gd)}};
            if (gd == GetDocEnum::RLZ)
              for (auto& p : rlz::Keys(rp)) kv.push_back(p);
            kv.push_back({"sets", SetsValue(sets)});
            kv.push_back({"block-size", IntStr(bs)});
            kv.push_back({"storing-factor", SfStr(sf)});
            Cell cell{.name = KeyedName("GCDA", kv), .make = Make(gd, sets, bs, sf, rp)};
            cell.block_size = bs;
            cell.storing_factor = sf;
            cells.push_back(std::move(cell));
          }
  }
  return cells;
}

}  // namespace bench::factories
