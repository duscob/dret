//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/5/26.
//
// The parameters of an RLZ parse of the document array (backend/rlz_da.h), after Puglisi and Zhukova,
// Document Retrieval Hacks, SEA 2021, Section 3. A phrase copies a stretch of the reference R or
// repeats one document (a run):
//
//   selection = none            no reference, every phrase a run: the paper's run-length DA (RLED)
//   runs = false                runs of length 1, the paper's literals: the paper's RLZ-DA (RLZD)
//   runs = true (default)       the longer of the match in R and the run, at each position
//
// Term(params) names the parse in its cache keys and benchmark names; every parameter that changes
// the stored structures is in it, and only those (threads is not).
//

#pragma once

#include <cstdint>
#include <format>
#include <stdexcept>
#include <string>

namespace dret::rlz {

// How the reference is chosen.
enum class Selection {
  kNone,    // no reference
  kRandom,  // segments chosen uniformly at random, without replacement, concatenated in DA order
  kKmer,    // segments chosen greedily by the frequencies of their k-mers (rlz/reference.h)
};

struct Params {
  Selection selection = Selection::kRandom;
  double ref_fraction = 0.01;  // target |R| / n, before pruning
  uint32_t segment = 1024;     // segment length, in cells
  uint64_t seed = 0;           // kRandom
  uint32_t k = 8;              // kKmer: the k-mer length, in cells
  double p = 0.5;              // kKmer: the l_p norm of a segment's score (the paper fixes 0.5)
  // kKmer: after a segment joins the reference, each of its k-mers' frequency drops by its occurrences
  // in the segment (false, the paper's rule) or to 0 (true, Liao et al.'s: a covered k-mer is worth
  // nothing more). The paper's rule keeps choosing near-copies of chosen segments when the frequent
  // k-mers occur in many similar segments: on Revision its reference parses worse than a random one.
  bool zero = false;
  bool runs = true;            // false: runs of length 1 (the paper's literals)
  bool prune = true;           // drop the reference cells no phrase copies
  // Parse threads, 0 for the hardware's. The parse is the same for any value (rlz/parse.h).
  uint32_t threads = 0;
};

inline void Validate(const Params& t_p) {
  if (t_p.selection == Selection::kNone) {
    if (!t_p.runs) throw std::invalid_argument("rlz: no reference and no runs would store the DA cell by cell");
    return;
  }
  if (!(t_p.ref_fraction > 0 && t_p.ref_fraction <= 1))
    throw std::invalid_argument("rlz: ref_fraction must be in (0, 1]");
  if (t_p.segment == 0) throw std::invalid_argument("rlz: segment must be positive");
  if (t_p.selection == Selection::kKmer) {
    if (t_p.k == 0 || t_p.k > t_p.segment) throw std::invalid_argument("rlz: k must be in [1, segment]");
    if (!(t_p.p > 0)) throw std::invalid_argument("rlz: p must be positive");
  }
}

// "rle"; "rnd-f0.01-s1024-seed0"; "km-f0.01-s1024-k8-p0.5", with "-zero" for the zeroing update; then
// "-r1" when runs have length 1 and "-noprune" when the reference is not pruned.
inline std::string Term(const Params& t_p) {
  if (t_p.selection == Selection::kNone) return "rle";
  auto term =
      t_p.selection == Selection::kKmer
          ? std::format("km-f{}-s{}-k{}-p{}{}", t_p.ref_fraction, t_p.segment, t_p.k, t_p.p, t_p.zero ? "-zero" : "")
          : std::format("rnd-f{}-s{}-seed{}", t_p.ref_fraction, t_p.segment, t_p.seed);
  if (!t_p.runs) term += "-r1";
  if (!t_p.prune) term += "-noprune";
  return term;
}

}  // namespace dret::rlz
