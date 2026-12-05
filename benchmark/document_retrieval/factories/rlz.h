//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/5/26.
//
// The RLZ-compressed DA in the benchmark (dret/backend/rlz_da.h): the parses a spec's "rlz" block
// asks for, and the keys that name them. Shared by every family that lists an RLZ backend.
//
// Names: ref=rnd|ref-fraction=<f>|segment=<s>, then seed=<seed> when not 0; or
// ref=kmer|ref-fraction=<f>|segment=<s>|k=<k>, then p=<p> when not 0.5 and update=zero for Liao et
// al.'s update (the paper's is the default); then runs=off for the paper's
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
  auto add = [&](dret::rlz::Params t_p) {
    for (bool runs : t_axes.runs) {
      t_p.runs = runs;
      t_p.prune = t_axes.prune;
      t_p.threads = t_axes.threads;
      dret::rlz::Validate(t_p);
      out.push_back(t_p);
    }
  };
  for (const auto& ref : t_axes.ref)
    for (auto f : t_axes.ref_fraction)
      for (auto s : t_axes.segment) {
        dret::rlz::Params p;
        p.ref_fraction = f;
        p.segment = s;
        if (ref == "kmer") {
          p.selection = dret::rlz::Selection::kKmer;
          for (auto k : t_axes.k)
            for (auto pn : t_axes.p)
              for (const auto& update : t_axes.update) {
                p.k = k;
                p.p = pn;
                p.zero = update == "zero";
                add(p);
              }
        } else {
          p.selection = dret::rlz::Selection::kRandom;
          for (auto seed : t_axes.seed) {
            p.seed = seed;
            add(p);
          }
        }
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

// The parses a get-doc backend fans out over: the grid for rlz, the run-length DA's for rle, and one
// unused entry for any other backend, so a family loops over them for every get_doc.
inline std::vector<dret::rlz::Params> ParsesOf(axes::GetDocEnum t_get_doc, const spec::RlzAxes& t_axes) {
  if (t_get_doc == axes::GetDocEnum::RLZ) return ParamsOf(t_axes);
  if (t_get_doc == axes::GetDocEnum::RLE) return {RleParams(t_axes)};
  return {dret::rlz::Params{}};
}

inline names::KV Keys(const dret::rlz::Params& t_p) {
  using dret::rlz::Selection;
  if (t_p.selection == Selection::kNone) return {};
  const bool kmer = t_p.selection == Selection::kKmer;
  return {{"ref", kmer ? "kmer" : "rnd"},
          {"ref-fraction", std::format("{}", t_p.ref_fraction)},
          {"segment", names::IntStr(t_p.segment)},
          {"seed", !kmer && t_p.seed ? names::IntStr(t_p.seed) : ""},
          {"k", kmer ? names::IntStr(t_p.k) : ""},
          {"p", kmer && t_p.p != 0.5 ? std::format("{}", t_p.p) : ""},
          {"update", kmer && t_p.zero ? "zero" : ""},
          {"runs", t_p.runs ? "" : "off"},
          {"prune", t_p.prune ? "" : "off"}};
}

// Construct mode with rebuild: the prefix of the parse's own files (the DA and the rest stay).
inline std::string RebuildPrefix(const dret::rlz::Params& t_p) {
  return dret::PrefixedKey(dret::kDefaultKeys.keys, dret::conf::kRlz, "da_", dret::rlz::Term(t_p));
}

}  // namespace bench::factories::rlz
