//
// ReversedView (doc_freq/rmq_core.h), the reversed document array the right core of an RMQ frequency
// index reads: ExpandUntil gives the documents of reversed positions [b, e) in order, stops where the
// callback says, and decodes the backend lazily -- at most about twice the positions it hands out, in
// chunks from the right end. It decoded the whole range first, which made CILCP's peek, two documents
// of a run that can span a whole document's occurrences, cost the run's length (CILCP over the
// wavelet tree 3.5-5x slower than ILCP on Page).
//

#include <gtest/gtest.h>

#include <cstddef>
#include <random>
#include <vector>

#include "dret/doc_freq/rmq_core.h"

namespace {

// A document array that counts the positions it decodes.
struct CountingBackend {
  std::vector<std::size_t> da;
  mutable std::size_t decoded = 0;

  std::size_t operator()(std::size_t t_i) const {
    ++decoded;
    return da[t_i];
  }

  template <typename F>
  void ExpandUntil(std::size_t t_b, std::size_t t_e, F&& t_f) const {
    for (std::size_t i = t_b; i < t_e; ++i) {
      ++decoded;
      if (!t_f(da[i])) return;
    }
  }

  std::size_t size() const { return da.size(); }
};

using View = dret::freq::ReversedView<CountingBackend>;

TEST(ReversedView, ExpandUntilGivesTheReversedRangeAndStopsLazily) {
  std::mt19937 rng(20261128);
  for (std::size_t n : {1u, 2u, 3u, 5u, 17u, 64u, 300u}) {
    CountingBackend backend;
    for (std::size_t i = 0; i < n; ++i) backend.da.push_back(rng() % 1000);
    View view;
    view.Bind(&backend, n);

    // The reversed array: position 0 stays, position j >= 1 is the backend's n - j.
    std::vector<std::size_t> rev(n);
    for (std::size_t j = 0; j < n; ++j) rev[j] = backend.da[j == 0 ? 0 : n - j];

    for (std::size_t b = 0; b < n; ++b)
      for (std::size_t e = b + 1; e <= n; ++e)
        for (std::size_t stop = 1; stop <= e - b; ++stop) {
          std::vector<std::size_t> got;
          backend.decoded = 0;
          view.ExpandUntil(b, e, [&got, stop](std::size_t d) {
            got.push_back(d);
            return got.size() < stop;
          });
          ASSERT_EQ(got, std::vector<std::size_t>(rev.begin() + b, rev.begin() + b + stop))
              << n << " " << b << " " << e << " " << stop;
          // Doubling chunks from kFirstChunk: never more than twice what was read plus the first chunk,
          // and never more than the range.
          EXPECT_LE(backend.decoded, std::min(e - b, 2 * stop + View::kFirstChunk)) << n << " " << b << " " << e;
        }
  }
}

}  // namespace
