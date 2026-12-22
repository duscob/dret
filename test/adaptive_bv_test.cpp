//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/22/26.
//
// AdaptiveBV (dret/adaptive_bv.h) against the plain bitvector at densities where each encoding is
// chosen, before and after a round trip through a stream.
//

#include <gtest/gtest.h>

#include <cstddef>
#include <random>
#include <sstream>
#include <vector>

#include <sdsl/bit_vectors.hpp>
#include <sdsl/io.hpp>

#include "dret/adaptive_bv.h"

namespace {

void ExpectSame(const dret::AdaptiveBV& t_bv, const sdsl::bit_vector& t_plain) {
  dret::AdaptiveBV::rank_1_type rank(&t_bv);
  dret::AdaptiveBV::select_1_type select(&t_bv);
  ASSERT_EQ(t_bv.size(), t_plain.size());
  std::size_t ones = 0;
  for (std::size_t i = 0; i < t_plain.size(); ++i) {
    ASSERT_EQ(rank(i), ones) << i;
    ASSERT_EQ(t_bv[i], t_plain[i] != 0) << i;
    if (t_plain[i]) ASSERT_EQ(select(++ones), i);
  }
  ASSERT_EQ(rank(t_plain.size()), ones);
}

TEST(AdaptiveBV, TakesTheEntropyEncodingOnlyAtHalfTheSpace) {
  std::mt19937 gen(20261222);
  for (const double density : {0.0, 0.001, 0.01, 0.1, 0.4, 0.9, 1.0}) {
    std::bernoulli_distribution one(density);
    sdsl::bit_vector plain(100003, 0);
    for (std::size_t i = 0; i < plain.size(); ++i) plain[i] = one(gen);
    plain[0] = 1;  // a run starts at the first position

    const dret::AdaptiveBV bv(plain);
    const auto sparse = sdsl::size_in_bytes(sdsl::sd_vector<>(plain));
    const auto entropy = sdsl::size_in_bytes(sdsl::rrr_vector<>(plain));
    EXPECT_EQ(bv.IsSparse(), sparse < 2 * entropy) << density;
    EXPECT_EQ(sdsl::size_in_bytes(bv), (bv.IsSparse() ? sparse : entropy) + 1) << density;
    if (density <= 0.1) EXPECT_TRUE(bv.IsSparse()) << density;
    if (density >= 0.9) EXPECT_FALSE(bv.IsSparse()) << density;
    ExpectSame(bv, plain);

    std::stringstream stream;
    bv.serialize(stream);
    dret::AdaptiveBV loaded;
    loaded.load(stream);
    EXPECT_EQ(loaded.IsSparse(), bv.IsSparse());
    ExpectSame(loaded, plain);

    const dret::AdaptiveBV copy = loaded;
    ExpectSame(copy, plain);
  }
}

}  // namespace
