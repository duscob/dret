//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 11/25/26.
//
// Document frequencies against a direct count: for every pattern and document, the number of
// occurrences of the pattern in the document's text (overlapping ones included), over every index
// that serves frequencies (doc_freq/frequencies.h, ComputesFrequencies), on versions of one random reference with
// a few short documents and one-character ones, so ranges hold repeated documents, documents once, and
// patterns that cross no delimiter but end at one.
//

#include <gtest/gtest.h>

#include <algorithm>
#include <functional>
#include <map>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "sr-index/r_index.h"

#include "dret/backend/da.h"
#include "dret/backend/diff_sa.h"
#include "dret/backend/rlcsa.h"
#include "dret/backend/rlz_da.h"
#include "dret/backend/sa_phi.h"
#include "dret/backend/wavelet_da.h"
#include "dret/doc_freq/gcda_counts.h"
#include "dret/doc_freq/gcda_occs_core.h"
#include "dret/doc_freq/rmq_core.h"
#include "dret/doc_list/doc_list_brute.h"
#include "dret/doc_list/doc_list_brute_backend.h"
#include "dret/doc_list/doc_list_gcda.h"
#include "dret/doc_list/doc_list_slp.h"

#include "base_test.h"

namespace {

using S = std::reference_wrapper<dret::GenericStorage>;
using A = dret::Alphabet<>;
using RC = sri::RIndexCount<S, A>;

template <typename TIndex>
struct Kind {
  using Index = TIndex;
  static Index Make(S t_storage) { return Index(t_storage); }
};

struct BruteRI : Kind<dret::DocListIdxBrute<S, A, sri::RIndex<S>>> {};
struct BruteSRI : Kind<dret::DocListIdxBrute<S, A>> {};
struct BruteDA : Kind<dret::DocListIdxBruteBackend<S>> {};
struct BruteSAPhi : Kind<dret::DocListIdxBruteBackend<S, A, RC, dret::backend::SAPhi<S, A::int_width>>> {};
struct BruteRLCSA : Kind<dret::DocListIdxBruteBackend<S, A, RC, dret::backend::RLCSA<S, A::int_width>>> {};
struct BruteGCDA : Kind<dret::DocListIdxSLP<S>> {};
// The RLZ-compressed DA: a small random reference, with runs and with runs of 1 (the paper's RLZ-DA);
// and the run-length DA.
inline dret::rlz::Params RlzParams(bool t_runs) {
  dret::rlz::Params p;
  p.ref_fraction = 0.05;
  p.segment = 16;
  p.runs = t_runs;
  return p;
}
using RlzBackend = dret::backend::RlzDA<S, A::int_width>;
struct BruteRLZ : Kind<dret::DocListIdxBruteBackend<S, A, RC, RlzBackend>> {
  static Index Make(S t_storage) { return Index(t_storage, RlzParams(true)); }
};
struct BruteRLZD : Kind<dret::DocListIdxBruteBackend<S, A, RC, RlzBackend>> {
  static Index Make(S t_storage) { return Index(t_storage, RlzParams(false)); }
};
struct BruteRLE : Kind<dret::DocListIdxBruteBackend<S, A, RC, RlzBackend>> {
  static Index Make(S t_storage) {
    dret::rlz::Params p;
    p.selection = dret::rlz::Selection::kNone;
    return Index(t_storage, p);
  }
};
struct BruteWT : Kind<dret::DocListIdxBruteBackend<S, A, RC, dret::backend::WaveletDA<S, A::int_width>>> {};
struct BruteDSA : Kind<dret::DocListIdxBruteBackend<S, A, RC, dret::backend::DiffSA<S, A::int_width>>> {
  static Index Make(S t_storage) { return Index(t_storage, 16); }
};
// Small blocks, so the sampled nodes cover most of a range and their counts carry the answer.
struct GCDA : Kind<dret::freq::DocFreqIdxGCDA<S>> {
  static Index Make(S t_storage) { return Index(t_storage, 4, 2); }
};
struct GCDARP : Kind<dret::freq::DocFreqIdxGCDA<S,
                                                A,
                                                RC,
                                                grammar::LightSLP<grammar::BasicSLP<sdsl::int_vector<>>,
                                                                  grammar::SampledSLP<>,
                                                                  grammar::Chunks<sdsl::int_vector<>, sdsl::int_vector<>>>,
                                                grammar::GCChunks<grammar::BasicSLP<sdsl::int_vector<>>,
                                                                  true,
                                                                  grammar::Chunks<sdsl::int_vector<>, sdsl::int_vector<>>>>> {
  static Index Make(S t_storage) { return Index(t_storage, 4, 2); }
};

// The RMQ cores with each oracle: the wavelet tree's rank, or the per-document ISAs over the
// differential suffix array (small sample spacing, so lookups cross samples).
using WT = dret::backend::WaveletDA<S, A::int_width>;
using DSA = dret::backend::DiffSA<S, A::int_width>;
using Rank = dret::freq::WtRankOracle<S, A::int_width>;
using Isa = dret::freq::DocIsaOracle<S, A::int_width>;
using Cores = dret::freq::Cores<S, A::int_width>;
template <template <typename> class TCoreOf>
struct RmqWT : Kind<dret::freq::DocFreqIdxRMQ<S, A, RC, WT, TCoreOf, Rank>> {};
template <template <typename> class TCoreOf>
struct RmqIsa : Kind<dret::freq::DocFreqIdxRMQ<S, A, RC, DSA, TCoreOf, Isa>> {
  static typename Kind<dret::freq::DocFreqIdxRMQ<S, A, RC, DSA, TCoreOf, Isa>>::Index Make(S t_storage) {
    return typename Kind<dret::freq::DocFreqIdxRMQ<S, A, RC, DSA, TCoreOf, Isa>>::Index(t_storage, 16u);
  }
};
struct GcdaOccsWT : Kind<dret::freq::DocFreqIdxGCDAOccs<S, A, RC, WT, Rank>> {};
struct GcdaOccsIsa : Kind<dret::freq::DocFreqIdxGCDAOccs<S, A, RC, DSA, Isa>> {
  static Index Make(S t_storage) { return Index(t_storage, 16u); }
};
struct SadaWT : RmqWT<Cores::Sada> {};
struct IlcpWT : RmqWT<Cores::Ilcp> {};
struct CilcpWT : RmqWT<Cores::Cilcp> {};
struct SadaIsa : RmqIsa<Cores::Sada> {};
struct IlcpIsa : RmqIsa<Cores::Ilcp> {};
struct CilcpIsa : RmqIsa<Cores::Cilcp> {};

using Kinds = testing::Types<BruteRI,
                             BruteSRI,
                             BruteDA,
                             BruteSAPhi,
                             BruteRLCSA,
                             BruteRLZ,
                             BruteRLZD,
                             BruteRLE,
                             BruteGCDA,
                             GCDA,
                             GCDARP,
                             BruteWT,
                             BruteDSA,
                             SadaWT,
                             IlcpWT,
                             CilcpWT,
                             SadaIsa,
                             IlcpIsa,
                             CilcpIsa,
                             GcdaOccsWT,
                             GcdaOccsIsa>;

using Freqs = std::map<std::size_t, std::size_t>;

template <typename TKind>
class DocFreqTest : public BaseConfigTests<8> {
 protected:
  void SetUp() override {
    std::mt19937 rng(20261126);
    std::uniform_int_distribution<int> base(0, 3), pos(0, 299), coin(0, 9);
    std::string ref;
    for (int i = 0; i < 300; ++i) ref += "ACGT"[base(rng)];
    for (int d = 0; d < 24; ++d) {
      std::string doc;
      if (d % 8 == 7) {
        doc = std::string(1, "ACGT"[base(rng)]);  // one character
      } else {
        doc = ref;
        for (int k = 0; k < 6; ++k) doc[pos(rng)] = "ACGT"[base(rng)];
        if (coin(rng) < 3) doc = doc.substr(0, 50 + pos(rng) / 3);
      }
      docs_.push_back(doc);
      data_ += doc;
      data_ += '\1';
    }
    Init(data_);

    std::set<std::string> patterns{"A", "C", "G", "T"};
    std::uniform_int_distribution<std::size_t> start(0, data_.size() - 1), len(1, 10);
    while (patterns.size() < 400) {
      auto p = data_.substr(start(rng), len(rng));
      if (p.find('\1') == std::string::npos) patterns.insert(p);
    }
    patterns_.assign(patterns.begin(), patterns.end());
  }

  // The occurrences of t_pattern in each document, overlapping ones included.
  Freqs Expected(const std::string& t_pattern) const {
    Freqs f;
    for (std::size_t d = 0; d < docs_.size(); ++d) {
      std::size_t n = 0;
      for (auto at = docs_[d].find(t_pattern); at != std::string::npos; at = docs_[d].find(t_pattern, at + 1)) ++n;
      if (n) f[d] = n;
    }
    return f;
  }

  std::string data_;
  std::vector<std::string> docs_;
  std::vector<std::string> patterns_;
};

TYPED_TEST_SUITE(DocFreqTest, Kinds);

TYPED_TEST(DocFreqTest, MatchesADirectCount) {
  dret::GenericStorage storage;
  auto index = TypeParam::Make(std::ref(storage));
  construct(index, this->config_);

  for (const auto& p : this->patterns_) {
    Freqs got;
    std::size_t reports = 0;
    dret::freq::Frequencies(index, p, [&](std::size_t d, std::size_t f) {
      got[d] += f;
      ++reports;
    });
    EXPECT_EQ(reports, got.size()) << "a document reported twice for '" << p << "'";
    EXPECT_EQ(got, this->Expected(p)) << "pattern '" << p << "'";
  }
}

}  // namespace
