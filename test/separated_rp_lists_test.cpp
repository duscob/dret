//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 11/29/26.
//
// dret::SeparatedRePairLists: every list comes back as it went in (operator[] and ForEach), the
// structure survives copies, moves and a stream round trip, and no rule spans two lists (the build
// throws if one does, so building over inputs where Re-Pair would otherwise pair across boundaries is
// the check).
//

#include <gtest/gtest.h>

#include <algorithm>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <grammar/slp_metadata.h>

#include "dret/slp/separated_rp_lists.h"

namespace {

using Lists = grammar::Chunks<>;
using Sep = dret::SeparatedRePairLists<>;

Lists MakeLists(const std::vector<std::vector<uint32_t>>& t_lists) {
  Lists lists;
  for (const auto& l : t_lists) lists.Insert(l.begin(), l.end());
  return lists;
}

// Sorted lists over [0, t_n_doc), many of them repeated in runs, as the sampled nodes' lists are: the
// pairs across boundaries (last of a list, first of the next) then repeat, and without separators
// Re-Pair would turn them into rules.
std::vector<std::vector<uint32_t>> RandomLists(std::size_t t_n_lists, uint32_t t_n_doc, uint32_t t_seed) {
  std::mt19937 gen(t_seed);
  std::uniform_int_distribution<uint32_t> len(1, 6), doc(0, t_n_doc - 1), coin(0, 2);
  std::vector<std::vector<uint32_t>> base;
  for (int b = 0; b < 8; ++b) {
    std::vector<uint32_t> l(len(gen));
    for (auto& d : l) d = doc(gen);
    std::sort(l.begin(), l.end());
    l.erase(std::unique(l.begin(), l.end()), l.end());
    base.push_back(l);
  }
  std::vector<std::vector<uint32_t>> lists;
  std::uniform_int_distribution<std::size_t> pick(0, base.size() - 1);
  while (lists.size() < t_n_lists) {
    if (coin(gen) == 0 && lists.size() >= 4) {
      // repeat a run of the lists so far
      const auto from = lists.size() - 4;
      for (std::size_t k = 0; k < 4 && lists.size() < t_n_lists; ++k) lists.push_back(lists[from + k]);
    } else {
      lists.push_back(base[pick(gen)]);
    }
  }
  return lists;
}

// Each list through operator[] and through ForEach (expanded into the report, same order).
void ExpectSameLists(const Sep& t_sep, const std::vector<std::vector<uint32_t>>& t_lists) {
  ASSERT_EQ(t_sep.size(), t_lists.size());
  for (std::size_t i = 0; i < t_lists.size(); ++i) {
    EXPECT_EQ(t_sep[i + 1], t_lists[i]) << "list " << i + 1;
    std::vector<uint32_t> reported;
    auto report = [&reported](std::size_t d) { reported.push_back(static_cast<uint32_t>(d)); };
    t_sep.ForEach(i + 1, report);
    EXPECT_EQ(reported, t_lists[i]) << "list " << i + 1 << " through ForEach";
  }
}

TEST(SeparatedRePairListsTest, SmallHandMade) {
  const std::vector<std::vector<uint32_t>> lists = {{0, 1, 2}, {0, 1, 2}, {1, 2}, {0, 1, 2}, {2}, {0, 1, 2}};
  const Sep sep(MakeLists(lists));
  ExpectSameLists(sep, lists);
  // {0, 1, 2} repeats, so Re-Pair builds rules, none across a boundary.
  EXPECT_GT(sep.GetSLP().GetRules().size(), 0u);
  EXPECT_EQ(sep.GetSLP().Sigma(), 2u);  // the separators are gone from the alphabet
}

TEST(SeparatedRePairListsTest, RandomRepetitiveLists) {
  for (uint32_t seed = 1; seed <= 20; ++seed) {
    const auto lists = RandomLists(500, 50, seed);
    const Sep sep(MakeLists(lists));
    ExpectSameLists(sep, lists);
    // Each list is a contiguous, non-empty run of the sequence: at most one symbol per element.
    uint64_t total = 0;
    for (const auto& l : lists) total += l.size();
    EXPECT_LE(sep.GetSequence().size(), total);
    EXPECT_GE(sep.GetSequence().size(), lists.size());
  }
}

// Many lists, so many separators: every pair with a separator occurs once, and Re-Pair's pair hash
// fills with the deletion marks those pairs leave. Before grammar aadd618 the hash grew only with its
// live pairs, so once the marks took every empty cell a lookup never ended (Genome-SAureus, b=8192,
// storing factor 4: 38k lists). The lists repeat, so rules form while the marks pile up.
TEST(SeparatedRePairListsTest, ManyLists) {
  std::vector<std::vector<uint32_t>> lists;
  for (uint32_t i = 0; i < 20000; ++i) {
    std::vector<uint32_t> l(i % 2 == 0 ? 62 : 61);
    for (uint32_t k = 0; k < l.size(); ++k) l[k] = k + 1;
    lists.push_back(std::move(l));
  }
  const Sep sep(MakeLists(lists));
  ExpectSameLists(sep, lists);
  EXPECT_EQ(sep.GetSLP().Sigma(), 62u);
  EXPECT_LT(sep.GetSequence().size(), 3 * lists.size());
}

// ForEach with an ExpandedRules, over the lists one query reads: the documents reported are the union of
// the lists, every one of them reported from a list that holds it, and a new query starts over.
TEST(SeparatedRePairListsTest, SkipsRulesExpandedInTheQuery) {
  dret::ExpandedRules rules;
  for (uint32_t seed = 1; seed <= 20; ++seed) {
    const auto lists = RandomLists(400, 50, seed);
    const Sep sep(MakeLists(lists));
    std::mt19937 gen(seed);
    std::uniform_int_distribution<std::size_t> pick(1, lists.size());
    std::size_t skipped = 0;
    for (int query = 0; query < 50; ++query) {
      rules.NewQuery();
      std::set<uint32_t> expected, reported;
      std::size_t n_reported = 0, n_listed = 0;
      for (int node = 0; node < 8; ++node) {
        const auto i = pick(gen);
        const auto& list = lists[i - 1];
        expected.insert(list.begin(), list.end());
        n_listed += list.size();
        auto report = [&](std::size_t d) {
          EXPECT_TRUE(std::binary_search(list.begin(), list.end(), static_cast<uint32_t>(d))) << "list " << i;
          reported.insert(static_cast<uint32_t>(d));
          ++n_reported;
        };
        sep.ForEach(i, rules, report);
      }
      EXPECT_EQ(reported, expected) << "seed " << seed << " query " << query;
      skipped += n_listed - n_reported;
    }
    EXPECT_GT(skipped, 0u) << "seed " << seed << ": the lists repeat, so some rule should be met twice";
  }
}

TEST(SeparatedRePairListsTest, CopyMoveAndStream) {
  const auto lists = RandomLists(300, 40, 7);
  auto* original = new Sep(MakeLists(lists));
  const Sep copied(*original);
  Sep assigned;
  assigned = *original;
  Sep moved(std::move(*original));
  delete original;  // the copies must not point into it
  ExpectSameLists(copied, lists);
  ExpectSameLists(assigned, lists);
  ExpectSameLists(moved, lists);

  std::stringstream ss;
  const auto written = copied.serialize(ss);
  EXPECT_EQ(written, sdsl::size_in_bytes(copied));
  Sep loaded;
  loaded.load(ss);
  EXPECT_EQ(static_cast<std::size_t>(ss.tellg()), written);
  EXPECT_TRUE(loaded == copied);
  ExpectSameLists(loaded, lists);
}

TEST(SeparatedRePairListsTest, SingleListsAndNoLists) {
  const std::vector<std::vector<uint32_t>> one = {{5}};
  ExpectSameLists(Sep(MakeLists(one)), one);

  const Sep none(Lists{});
  EXPECT_EQ(none.size(), 0u);
  EXPECT_EQ(Sep().size(), 0u);
}

TEST(SeparatedRePairListsTest, RejectsEmptyList) {
  const std::vector<std::vector<uint32_t>> lists = {{1, 2}, {}, {3}};
  EXPECT_THROW(Sep{MakeLists(lists)}, std::invalid_argument);
}

}  // namespace
