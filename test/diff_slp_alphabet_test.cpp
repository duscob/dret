//
// DifferentialSLP over a sequence whose shifted differences do not fit RePair's int symbols: over a suffix array
// they reach about 2n, past INT_MAX once the text is over 1 GiB (Clade-EColi, Page-big). RePair then runs over
// the ranks of the distinct symbols and the grammar is mapped back (BuildBaseGrammar). The test lowers the limit
// so a small suffix array takes that path, and checks the expansion against the sequence, over the whole range and
// over random ranges, with and without the stop, and after a serialize/load round trip; the path that fits must
// give the same sequence.
//

#include <gtest/gtest.h>

#include <algorithm>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <sdsl/int_vector.hpp>
#include <sdsl/suffix_arrays.hpp>

#include "dret/slp/differential_slp.h"

namespace {

using DSLP = dret::DifferentialSLP<>;

// The suffix array of a repetitive text: copies of a random string with a few mutations.
sdsl::int_vector<> RepetitiveSA(std::size_t t_copies, std::size_t t_len, uint32_t t_seed) {
  std::mt19937 rng(t_seed);
  std::uniform_int_distribution<int> base(0, 3), coin(0, 99);
  std::string ref;
  for (std::size_t i = 0; i < t_len; ++i) ref += "ACGT"[base(rng)];
  std::string text;
  for (std::size_t c = 0; c < t_copies; ++c) {
    auto doc = ref;
    for (auto& ch : doc)
      if (coin(rng) == 0) ch = "ACGT"[base(rng)];
    text += doc;
    text += '\1';
  }
  sdsl::int_vector<> sa(text.size(), 0, 64);
  sdsl::algorithm::calculate_sa(reinterpret_cast<const unsigned char*>(text.data()), text.size(), sa);
  return sa;
}

uint64_t MaxSymbol(const sdsl::int_vector<>& t_seq) {
  int64_t min_diff = 0;
  for (std::size_t i = 1; i < t_seq.size(); ++i)
    min_diff = std::min(min_diff, static_cast<int64_t>(t_seq[i]) - static_cast<int64_t>(t_seq[i - 1]));
  uint64_t max_symbol = t_seq[0] - min_diff;
  for (std::size_t i = 1; i < t_seq.size(); ++i)
    max_symbol = std::max<uint64_t>(max_symbol, t_seq[i] - t_seq[i - 1] - min_diff);
  return max_symbol;
}

DSLP Build(const sdsl::int_vector<>& t_seq, uint64_t t_limit, uint32_t t_block_size) {
  DSLP dslp;
  auto compact_seq = dslp.BuildBaseGrammar(t_seq, t_limit);
  dslp.FinishCompute(t_block_size, compact_seq);
  return dslp;
}

std::vector<uint64_t> Expand(const DSLP& t_dslp, std::size_t t_b, std::size_t t_e) {
  std::vector<uint64_t> out;
  auto report = [&out](auto v) { out.push_back(static_cast<uint64_t>(v)); };
  dret::ExpandSLP(t_dslp, t_b, t_e, report);
  return out;
}

void ExpectSequence(const DSLP& t_dslp, const sdsl::int_vector<>& t_seq) {
  const std::size_t n = t_seq.size();
  ASSERT_EQ(t_dslp.SeqSize(), n);
  EXPECT_EQ(Expand(t_dslp, 0, n), std::vector<uint64_t>(t_seq.begin(), t_seq.end()));

  std::mt19937 rng(7);
  std::uniform_int_distribution<std::size_t> pos(0, n - 1);
  for (int k = 0; k < 500; ++k) {
    auto b = pos(rng), e = pos(rng);
    if (b > e) std::swap(b, e);
    ++e;
    ASSERT_EQ(Expand(t_dslp, b, e), std::vector<uint64_t>(t_seq.begin() + b, t_seq.begin() + e)) << b << " " << e;

    // The stop: the first values up to a random count.
    const std::size_t stop = 1 + pos(rng) % (e - b);
    std::vector<uint64_t> got;
    auto report = [&got, stop](auto v) {
      got.push_back(static_cast<uint64_t>(v));
      return got.size() < stop;
    };
    dret::ExpandSLPUntil(t_dslp, b, e, report);
    ASSERT_EQ(got, std::vector<uint64_t>(t_seq.begin() + b, t_seq.begin() + b + stop)) << b << " " << e;
  }
}

TEST(DiffSLPAlphabet, DenseAlphabetGivesTheSequence) {
  const auto sa = RepetitiveSA(40, 300, 20261128);
  const auto n = sa.size();
  const auto max_symbol = MaxSymbol(sa);
  // One less than the fitting path needs, so the dense path runs.
  const uint64_t limit = max_symbol + n / 2;
  for (uint32_t bs : {1u, 16u, 256u}) {
    const auto dense = Build(sa, limit, bs);
    EXPECT_EQ(dense.Sigma(), max_symbol);  // terminals are the symbols, as on the fitting path
    ExpectSequence(dense, sa);

    std::stringstream buf;
    dense.serialize(buf);
    DSLP loaded;
    loaded.load(buf);
    ExpectSequence(loaded, sa);

    const auto fits = Build(sa, std::numeric_limits<int>::max(), bs);
    EXPECT_EQ(fits.Sigma(), max_symbol);
    ExpectSequence(fits, sa);
  }
}

// Compute gives the structure the indexes store: every field at the width of its largest value.
TEST(DiffSLPAlphabet, ComputePacksEveryField) {
  const auto sa = RepetitiveSA(40, 300, 20261222);
  DSLP dslp;
  dslp.Compute(sa, 16);
  ExpectSequence(dslp, sa);
  auto expect_packed = [](const sdsl::int_vector<>& t_v, const char* t_name) {
    EXPECT_EQ(t_v.width(), sdsl::bits::hi(*std::max_element(t_v.begin(), t_v.end())) + 1) << t_name;
  };
  expect_packed(dslp.GetRules(), "rules");
  expect_packed(dslp.GetRulesLengths(), "lengths");
  expect_packed(dslp.GetRoots(), "roots");
  expect_packed(dslp.GetSpanSums(), "span sums");
  expect_packed(dslp.GetSamples(), "samples");
}

TEST(DiffSLPAlphabet, TooManyDistinctSymbolsThrows) {
  const auto sa = RepetitiveSA(4, 50, 3);
  DSLP dslp;
  EXPECT_THROW(dslp.BuildBaseGrammar(sa, sa.size() / 2 + 1), std::length_error);
}

}  // namespace
