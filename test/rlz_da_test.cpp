//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/5/26.
//
// The RLZ-compressed document array (backend/rlz_da.h, rlz/parse.h): every parameter set decodes the
// sequence it was built from -- by position, by range, in order with a stop -- on random and repetitive
// sequences, runs, a single cell, and chunks small enough that phrases meet their boundaries; no
// reference gives the run-length encoding; pruning keeps the decode and never grows the reference; the
// parse does not depend on the thread count; the backend built from a collection matches the plain DA
// and survives its stream serialization.
//

#include <gtest/gtest.h>

#include <algorithm>
#include <cstdint>
#include <functional>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "dret/backend/da.h"
#include "dret/backend/rlz_da.h"
#include "dret/rlz/parse.h"

#include "base_test.h"

namespace {

using S = std::reference_wrapper<dret::GenericStorage>;
using Rlz = dret::backend::RlzDA<S, 8>;
using dret::rlz::Params;
using dret::rlz::Selection;

sdsl::int_vector<> ToIV(const std::vector<uint64_t>& t_v) {
  sdsl::int_vector<> iv(t_v.size(), 0, 64);
  for (std::size_t i = 0; i < t_v.size(); ++i) iv[i] = t_v[i];
  sdsl::util::bit_compress(iv);
  return iv;
}

std::vector<uint64_t> RandomSeq(std::size_t t_n, uint64_t t_sigma, uint64_t t_seed) {
  std::mt19937_64 rng(t_seed);
  std::vector<uint64_t> v(t_n);
  for (auto& x : v) x = rng() % t_sigma;
  return v;
}

// Copies of a random base with a few changes, long runs and periodic stretches, as a DA of a
// repetitive collection looks.
std::vector<uint64_t> RepetitiveSeq(uint64_t t_seed) {
  std::mt19937_64 rng(t_seed);
  auto base = RandomSeq(300, 50, t_seed + 1);
  std::vector<uint64_t> v;
  for (int copy = 0; copy < 40; ++copy) {
    auto c = base;
    for (int k = 0; k < 4; ++k) c[rng() % c.size()] = rng() % 60;
    v.insert(v.end(), c.begin(), c.end());
    if (copy % 7 == 3) v.insert(v.end(), 50 + rng() % 200, rng() % 50);
    if (copy % 11 == 5)
      for (int k = 0; k < 120; ++k) v.push_back(k % 3);
  }
  return v;
}

std::vector<Params> ParamGrid() {
  std::vector<Params> grid;
  Params rle;
  rle.selection = Selection::kNone;
  grid.push_back(rle);
  for (double f : {0.005, 0.1, 1.0})
    for (uint32_t s : {1u, 7u, 64u})
      for (bool runs : {true, false})
        for (bool prune : {true, false}) {
          Params p;
          p.selection = Selection::kRandom;
          p.ref_fraction = f;
          p.segment = s;
          p.seed = s * 31 + (runs ? 1 : 0);
          p.runs = runs;
          p.prune = prune;
          grid.push_back(p);
        }
  for (double f : {0.005, 0.1, 1.0})
    for (uint32_t s : {1u, 7u, 64u})
      for (bool runs : {true, false}) {
        Params p;
        p.selection = Selection::kKmer;
        p.ref_fraction = f;
        p.segment = s;
        p.k = std::min(4u, s);
        p.runs = runs;
        grid.push_back(p);
        p.zero = true;
        grid.push_back(p);
      }
  return grid;
}

class RlzDATest : public BaseConfigTests<8> {
 protected:
  void SetUp() override { Init(std::string("unused")); }

  // Builds t_seq under t_p with chunks of t_chunk cells, stores it, and loads a fresh backend.
  void CheckDecode(const std::vector<uint64_t>& t_seq, const Params& t_p, uint64_t t_chunk) {
    const std::string what =
        dret::rlz::Term(t_p) + " chunk " + std::to_string(t_chunk) + " n " + std::to_string(t_seq.size());
    auto parse = dret::rlz::Build(ToIV(t_seq), t_p, t_chunk);
    const auto ref_size = parse.ref.size();
    Rlz::Store(parse, t_p, config_);

    dret::GenericStorage storage;
    Rlz rlz(std::ref(storage), t_p);
    rlz.load(config_);
    ASSERT_EQ(rlz.size(), t_seq.size()) << what;
    ASSERT_EQ(rlz.reference_size(), ref_size) << what;

    for (std::size_t i = 0; i < t_seq.size(); ++i) ASSERT_EQ(rlz(i), t_seq[i]) << what << " i " << i;

    auto range = [&rlz](std::size_t b, std::size_t e) {
      std::vector<uint64_t> got;
      auto report = [&got](std::size_t d) { got.push_back(d); };
      rlz(b, e, report);
      return got;
    };
    ASSERT_EQ(range(0, t_seq.size()), t_seq) << what;

    // ExpandRuns: the runs, expanded, are the range; none is empty; the run count is at most the
    // positions' and at least the range's maximal runs.
    auto by_runs = [&rlz, &what](std::size_t b, std::size_t e) {
      std::vector<uint64_t> got;
      std::size_t calls = 0;
      auto report = [&](std::size_t d, std::size_t l) {
        EXPECT_GT(l, 0u) << what;
        ++calls;
        got.insert(got.end(), l, d);
      };
      rlz.ExpandRuns(b, e, report);
      return std::pair{got, calls};
    };
    auto maximal_runs = [&t_seq](std::size_t b, std::size_t e) {
      std::size_t r = b < e;
      for (std::size_t i = b + 1; i < e; ++i) r += t_seq[i] != t_seq[i - 1];
      return r;
    };
    {
      const auto [got, calls] = by_runs(0, t_seq.size());
      ASSERT_EQ(got, t_seq) << what;
      EXPECT_GE(calls, maximal_runs(0, t_seq.size())) << what;
      // No reference: every phrase is a run, maximal but where the parse chunks cut it, and each is
      // one call.
      if (t_p.selection == Selection::kNone)
        EXPECT_LE(calls, maximal_runs(0, t_seq.size()) + (t_seq.size() - 1) / t_chunk) << what;
    }

    std::mt19937_64 rng(t_seq.size() + t_p.segment);
    for (int k = 0; k < 300; ++k) {
      std::size_t b = rng() % t_seq.size(), e = rng() % (t_seq.size() + 1);
      if (b > e) std::swap(b, e);
      ASSERT_EQ(range(b, e), std::vector<uint64_t>(t_seq.begin() + b, t_seq.begin() + e))
          << what << " " << b << " " << e;
      ASSERT_EQ(by_runs(b, e).first, std::vector<uint64_t>(t_seq.begin() + b, t_seq.begin() + e))
          << what << " runs " << b << " " << e;

      if (b == e) continue;
      const std::size_t stop = 1 + rng() % (e - b);
      std::vector<uint64_t> got;
      rlz.ExpandUntil(b, e, [&got, stop](std::size_t d) {
        got.push_back(d);
        return got.size() < stop;
      });
      ASSERT_EQ(got, std::vector<uint64_t>(t_seq.begin() + b, t_seq.begin() + b + stop)) << what << " stop " << stop;
    }
    // Every range ending at a chunk boundary, from a few cells before it.
    for (std::size_t c = t_chunk; c < t_seq.size(); c += t_chunk)
      for (std::size_t back : {1, 2, 5})
        if (back <= c)
          ASSERT_EQ(range(c - back, c + 1), std::vector<uint64_t>(t_seq.begin() + c - back, t_seq.begin() + c + 1))
              << what << " boundary " << c;
  }

  void CheckAll(const std::vector<uint64_t>& t_seq) {
    for (const auto& p : ParamGrid())
      for (uint64_t chunk : {dret::rlz::kChunkCells, uint64_t{97}}) CheckDecode(t_seq, p, chunk);
  }
};

TEST_F(RlzDATest, DecodesRandomSequences) {
  CheckAll(RandomSeq(3000, 5, 1));
}

TEST_F(RlzDATest, DecodesRepetitiveSequences) {
  CheckAll(RepetitiveSeq(2));
}

TEST_F(RlzDATest, DecodesOneRunAndOneCell) {
  CheckAll(std::vector<uint64_t>(2000, 7));
  CheckAll(std::vector<uint64_t>{3});
}

TEST_F(RlzDATest, NoReferenceIsTheRunLengthEncoding) {
  const auto seq = RepetitiveSeq(3);
  std::size_t runs = 1;
  for (std::size_t i = 1; i < seq.size(); ++i) runs += seq[i] != seq[i - 1];
  Params p;
  p.selection = Selection::kNone;
  const auto parse = dret::rlz::Build(ToIV(seq), p);
  EXPECT_EQ(parse.ref.size(), 0u);
  EXPECT_EQ(parse.starts.size(), runs);
}

TEST_F(RlzDATest, RunsOffGivesUnitRunsAndRunsOnGivesLongerOnes) {
  const auto seq = RepetitiveSeq(4);
  // The length of each run phrase of a parse.
  auto run_lengths = [&seq](const dret::rlz::Parse& t_parse) {
    std::vector<uint64_t> lengths;
    for (std::size_t x = 0; x < t_parse.sources.size(); ++x) {
      if (t_parse.sources[x] < t_parse.ref.size()) continue;  // a copy
      const uint64_t end = x + 1 < t_parse.starts.size() ? t_parse.starts[x + 1] : seq.size();
      lengths.push_back(end - t_parse.starts[x]);
    }
    return lengths;
  };
  Params p;
  p.ref_fraction = 0.05;
  p.segment = 64;
  p.runs = false;
  for (auto l : run_lengths(dret::rlz::Build(ToIV(seq), p))) ASSERT_EQ(l, 1u);
  p.runs = true;
  const auto on = run_lengths(dret::rlz::Build(ToIV(seq), p));
  EXPECT_TRUE(std::any_of(on.begin(), on.end(), [](uint64_t l) { return l > 1; }));
}

TEST_F(RlzDATest, PruningNeverGrowsTheReference) {
  const auto seq = RepetitiveSeq(5);
  for (double f : {0.01, 0.1, 0.5}) {
    Params p;
    p.ref_fraction = f;
    p.segment = 32;
    p.prune = false;
    const auto full = dret::rlz::Build(ToIV(seq), p);
    p.prune = true;
    const auto pruned = dret::rlz::Build(ToIV(seq), p);
    EXPECT_LE(pruned.ref.size(), full.ref.size()) << f;
    EXPECT_EQ(pruned.starts, full.starts) << f;
  }
}

TEST_F(RlzDATest, TheParseDoesNotDependOnTheThreadCount) {
  const auto seq = RepetitiveSeq(6);
  Params p;
  p.ref_fraction = 0.05;
  p.segment = 16;
  p.threads = 1;
  const auto one = dret::rlz::Build(ToIV(seq), p, 97);
  p.threads = 8;
  const auto eight = dret::rlz::Build(ToIV(seq), p, 97);
  EXPECT_EQ(one.starts, eight.starts);
  EXPECT_TRUE(one.sources == eight.sources);
  EXPECT_TRUE(one.ref == eight.ref);
}

// One block repeated over most of the DA, the rest distinct: a reference of one segment is the block.
TEST_F(RlzDATest, KmerSelectionTakesTheMostFrequentBlock) {
  const uint32_t s = 64;
  auto block = RandomSeq(s, 1000, 7);
  std::vector<uint64_t> seq;
  uint64_t fresh = 1000;
  for (int g = 0; g < 40; ++g)
    for (uint32_t i = 0; i < s; ++i) seq.push_back(g < 10 ? fresh++ : block[i]);
  Params p;
  p.selection = Selection::kKmer;
  p.segment = s;
  p.k = 4;
  p.ref_fraction = 1.0 / 40;
  p.prune = false;
  const auto ref = dret::rlz::SelectReference(ToIV(seq), p);
  ASSERT_EQ(ref.size(), s);
  for (uint32_t i = 0; i < s; ++i) EXPECT_EQ(ref[i], block[i]) << i;
  // The paper's update lowers a k-mer's frequency only by its occurrences in the chosen segment (here
  // from 30 to 29), so a second copy of the block still outscores the distinct segments.
  p.ref_fraction = 2.0 / 40;
  const auto two = dret::rlz::SelectReference(ToIV(seq), p);
  ASSERT_EQ(two.size(), 2 * s);
  for (uint32_t i = 0; i < 2 * s; ++i) EXPECT_EQ(two[i], block[i % s]) << i;
  // Liao et al.'s update zeroes the block's k-mers: the other segment is one of the distinct ones
  // (which one depends on the counter collisions of a table this small), before the block in DA order.
  p.zero = true;
  const auto zeroed = dret::rlz::SelectReference(ToIV(seq), p);
  ASSERT_EQ(zeroed.size(), 2 * s);
  ASSERT_GE(zeroed[0], 1000u);
  EXPECT_EQ((zeroed[0] - 1000) % s, 0u);
  for (uint32_t i = 0; i < s; ++i) EXPECT_EQ(zeroed[i], zeroed[0] + i) << i;
  for (uint32_t i = 0; i < s; ++i) EXPECT_EQ(zeroed[s + i], block[i]) << i;
}

TEST_F(RlzDATest, KmerSelectionDoesNotDependOnTheThreadCount) {
  const auto seq = RepetitiveSeq(8);
  Params p;
  p.selection = Selection::kKmer;
  p.ref_fraction = 0.05;
  p.segment = 32;
  p.k = 6;
  p.threads = 1;
  const auto one = dret::rlz::SelectReference(ToIV(seq), p);
  p.threads = 8;
  const auto eight = dret::rlz::SelectReference(ToIV(seq), p);
  EXPECT_TRUE(one == eight);
  p.zero = true;
  const auto zero_eight = dret::rlz::SelectReference(ToIV(seq), p);
  p.threads = 1;
  EXPECT_TRUE(zero_eight == dret::rlz::SelectReference(ToIV(seq), p));
  EXPECT_EQ(one.size(), dret::rlz::SegmentsWanted(seq.size(), p) * 32);
}

// The references of several fractions are prefixes of one greedy order, kept between calls: taken from
// it, the largest fraction first or last, they equal the references selected from scratch.
TEST_F(RlzDATest, KmerSelectionReusesItsOrderAcrossFractions) {
  const auto seq = ToIV(RepetitiveSeq(8));
  const std::vector<double> fractions{0.2, 0.1, 0.05, 0.01};
  for (bool zero : {false, true}) {
    Params p;
    p.selection = Selection::kKmer;
    p.segment = 16;
    p.k = 4;
    p.zero = zero;
    std::vector<sdsl::int_vector<>> fresh;
    for (double f : fractions) {
      dret::rlz::kmer::ClearMemo();
      p.ref_fraction = f;
      fresh.push_back(dret::rlz::SelectReference(seq, p));
    }
    dret::rlz::kmer::ClearMemo();
    for (std::size_t i = 0; i < fractions.size(); ++i) {  // largest first: one selection
      p.ref_fraction = fractions[i];
      EXPECT_TRUE(dret::rlz::SelectReference(seq, p) == fresh[i]) << zero << " " << fractions[i];
    }
    for (std::size_t i = fractions.size(); i-- > 0;) {  // smallest first: the memo grows
      p.ref_fraction = fractions[i];
      EXPECT_TRUE(dret::rlz::SelectReference(seq, p) == fresh[i]) << zero << " " << fractions[i] << " ascending";
    }
    // Another k does not reuse the order.
    p.k = 5;
    p.ref_fraction = fractions[1];
    const auto other = dret::rlz::SelectReference(seq, p);
    dret::rlz::kmer::ClearMemo();
    EXPECT_TRUE(other == dret::rlz::SelectReference(seq, p)) << zero;
  }
  // Another DA does not reuse it either.
  Params p;
  p.selection = Selection::kKmer;
  p.segment = 16;
  p.k = 4;
  p.ref_fraction = 0.1;
  (void)dret::rlz::SelectReference(seq, p);
  const auto other_da = ToIV(RandomSeq(seq.size(), 9, 3));
  const auto got = dret::rlz::SelectReference(other_da, p);
  dret::rlz::kmer::ClearMemo();
  EXPECT_TRUE(got == dret::rlz::SelectReference(other_da, p));
}

TEST_F(RlzDATest, TheTermNamesEveryParameterThatChangesTheParse) {
  Params p;
  EXPECT_EQ(dret::rlz::Term(p), "rnd-f0.01-s1024-seed0");
  p.runs = false;
  p.prune = false;
  p.threads = 4;
  EXPECT_EQ(dret::rlz::Term(p), "rnd-f0.01-s1024-seed0-r1-noprune");
  p.selection = Selection::kKmer;
  EXPECT_EQ(dret::rlz::Term(p), "km-f0.01-s1024-k8-p0.5-r1-noprune");
  p.zero = true;
  EXPECT_EQ(dret::rlz::Term(p), "km-f0.01-s1024-k8-p0.5-zero-r1-noprune");
  p.k = 2000;
  EXPECT_THROW(dret::rlz::Validate(p), std::invalid_argument);
  p.selection = Selection::kNone;
  EXPECT_THROW(dret::rlz::Validate(p), std::invalid_argument);
  p.runs = true;
  EXPECT_EQ(dret::rlz::Term(p), "rle");
}

// Over a collection: built by construct(), against the plain DA, then through the stream alone.
class RlzDACollectionTest : public BaseConfigTests<8> {
 protected:
  void SetUp() override {
    std::mt19937 rng(20261205);
    std::string ref;
    for (int i = 0; i < 400; ++i) ref += "ACGT"[rng() % 4];
    std::string data;
    for (int d = 0; d < 60; ++d) {
      auto doc = ref;
      for (int k = 0; k < 6; ++k) doc[rng() % doc.size()] = "ACGT"[rng() % 4];
      data += doc;
      data += '\1';
    }
    Init(data);
  }
};

TEST_F(RlzDACollectionTest, MatchesThePlainDAAndRoundTripsThroughAStream) {
  dret::GenericStorage da_storage;
  dret::backend::PlainDA<S, 8> da(std::ref(da_storage));
  construct(da, config_);
  da.load(config_);

  for (const auto& p : ParamGrid()) {
    const auto what = dret::rlz::Term(p);
    dret::GenericStorage storage;
    Rlz rlz(std::ref(storage), p);
    construct(rlz, config_);
    rlz.load(config_);
    ASSERT_EQ(rlz.size(), da.size()) << what;
    for (std::size_t i = 0; i < da.size(); ++i) ASSERT_EQ(rlz(i), da(i)) << what << " i " << i;
    std::vector<uint64_t> expected, got;
    auto re = [&expected](std::size_t d) { expected.push_back(d); };
    auto rg = [&got](std::size_t d) { got.push_back(d); };
    da(0, da.size(), re);
    rlz(0, rlz.size(), rg);
    ASSERT_EQ(got, expected) << what;

    std::stringstream stream;
    sdsl::serialize(rlz, stream);
    dret::GenericStorage storage2;
    Rlz loaded(std::ref(storage2), p);
    loaded.load(stream, config_.keys);
    std::vector<uint64_t> a, b;
    auto ra = [&a](std::size_t d) { a.push_back(d); };
    auto rb = [&b](std::size_t d) { b.push_back(d); };
    rlz(0, rlz.size(), ra);
    loaded(0, loaded.size(), rb);
    ASSERT_EQ(a, b) << what;
    EXPECT_EQ(stream.peek(), std::char_traits<char>::eof()) << what;
    const auto sizes = rlz.GetSizeReport(), sizes_loaded = loaded.GetSizeReport();
    ASSERT_EQ(sizes.size(), sizes_loaded.size()) << what;
    for (std::size_t k = 0; k < sizes.size(); ++k) {
      EXPECT_EQ(sizes[k].name, sizes_loaded[k].name) << what;
      EXPECT_EQ(sizes[k].bytes, sizes_loaded[k].bytes) << what << " " << sizes[k].name;
    }
  }
}

}  // namespace
