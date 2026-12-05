//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/5/26.
//
// The RLZ-compressed DA in the benchmark (dret/backend/rlz_da.h): the parses a spec's "rlz" block
// asks for, and the keys that name them. Shared by every family that lists an RLZ backend.
//
// Names: ref=rnd|ref-fraction=<f>|segment=<s>, then seed=<seed> when not 0, runs=off for the paper's
// RLZ-DA and prune=off when the reference is not pruned. The run-length DA has no keys.
//

#pragma once

#include <format>
#include <string>
#include <vector>

#include "dret/config.h"
#include "dret/rlz/params.h"

#include "../spec.h"
#include "names.h"

namespace bench::factories::rlz {

// Every parse of the grid, in the order of its axes.
inline std::vector<dret::rlz::Params> ParamsOf(const spec::RlzAxes& t_axes) {
  std::vector<dret::rlz::Params> out;
  for (auto f : t_axes.ref_fraction)
    for (auto s : t_axes.segment)
      for (auto seed : t_axes.seed)
        for (bool runs : t_axes.runs) {
          dret::rlz::Params p;
          p.selection = dret::rlz::Selection::kRandom;
          p.ref_fraction = f;
          p.segment = s;
          p.seed = seed;
          p.runs = runs;
          p.prune = t_axes.prune;
          p.threads = t_axes.threads;
          dret::rlz::Validate(p);
          out.push_back(p);
        }
  return out;
}

// The run-length DA.
inline dret::rlz::Params RleParams(const spec::RlzAxes& t_axes) {
  dret::rlz::Params p;
  p.selection = dret::rlz::Selection::kNone;
  p.threads = t_axes.threads;
  return p;
}

inline names::KV Keys(const dret::rlz::Params& t_p) {
  if (t_p.selection == dret::rlz::Selection::kNone) return {};
  return {{"ref", "rnd"},
          {"ref-fraction", std::format("{}", t_p.ref_fraction)},
          {"segment", names::IntStr(t_p.segment)},
          {"seed", t_p.seed ? names::IntStr(t_p.seed) : ""},
          {"runs", t_p.runs ? "" : "off"},
          {"prune", t_p.prune ? "" : "off"}};
}

// Construct mode with rebuild: the prefix of the parse's own files (the DA and the rest stay).
inline std::string RebuildPrefix(const dret::rlz::Params& t_p) {
  return dret::PrefixedKey(dret::kDefaultKeys.keys, dret::conf::kRlz, "da_", dret::rlz::Term(t_p));
}

}  // namespace bench::factories::rlz
