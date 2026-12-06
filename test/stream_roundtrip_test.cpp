//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 11/25/26.
//
// Every listing family through its serialization: build an index, serialize it to a stream, load a
// fresh one from that stream alone (a new storage, the cache directory deleted), and require the same
// answers, the same size report and the same size, with the stream read to its end, and the same
// bytes when the loaded index is serialized again (no path or other trace of the cache in them). The load reads
// the structures back in the order serialize() wrote them, which is what a component's field list
// (dret/fields.h) guarantees and what hand-written methods used to keep in step by hand.
//

#include <gtest/gtest.h>

#include <algorithm>
#include <filesystem>
#include <functional>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "sr-index/r_index.h"

#include "dret/backend/da.h"
#include "dret/backend/rlcsa.h"
#include "dret/backend/rlz_da.h"
#include "dret/backend/sa_phi.h"
#include "dret/doc_list/doc_list_brute.h"
#include "dret/doc_list/doc_list_brute_backend.h"
#include "dret/doc_list/doc_list_gcda.h"
#include "dret/doc_list/doc_list_gcda_backend.h"
#include "dret/doc_list/doc_list_pdl.h"
#include "dret/doc_list/doc_list_rmq.h"
#include "dret/doc_list/doc_list_slp.h"

#include "base_test.h"

namespace {

using S = std::reference_wrapper<dret::GenericStorage>;
using A = dret::Alphabet<>;
using RC = sri::RIndexCount<S, A>;

template <typename TIndex, typename... TArgs>
struct Kind {
  using Index = TIndex;
  static Index Make(S t_storage) { return Index(t_storage); }
};

struct BruteRI : Kind<dret::DocListIdxBrute<S, A, sri::RIndex<S>>> {};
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
struct GCDA : Kind<dret::gcda::DocListIdxGCDA<S>> {
  static Index Make(S t_storage) { return Index(t_storage, 8, 4); }
};
struct GCDADiff : Kind<dret::dgcda::DocListIdxDGCDA<S>> {
  static Index Make(S t_storage) { return Index(t_storage, 8, 4); }
};
struct GCDAOverDA : Kind<dret::gcda::DocListIdxGCDABackend<S, A, RC, dret::backend::PlainDA<S, A::int_width>>> {
  static Index Make(S t_storage) { return Index(t_storage, 8, 4); }
};
// GCDA with the Re-Pair lists separated per list (dret::SeparatedRePairLists, Elias-Fano starts).
using GL = grammar::LightSLP<grammar::BasicSLP<sdsl::int_vector<>>,
                             grammar::SampledSLP<>,
                             grammar::Chunks<sdsl::int_vector<>, sdsl::int_vector<>>>;
struct GCDASepLists : Kind<dret::gcda::DocListIdxGCDA<S, A, RC, GL, dret::SeparatedRePairLists<>>> {
  static Index Make(S t_storage) { return Index(t_storage, 8, 4); }
};
// GCDA over the light grammar with span lengths (benchmark "light-lengths").
using GLL = grammar::LightSLP<grammar::SLP<sdsl::int_vector<>, sdsl::int_vector<>>,
                              grammar::SampledSLP<>,
                              grammar::Chunks<sdsl::int_vector<>, sdsl::int_vector<>>>;
struct GCDALightLengths : Kind<dret::gcda::DocListIdxGCDA<S, A, RC, GLL, dret::SeparatedRePairLists<>>> {
  static Index Make(S t_storage) { return Index(t_storage, 8, 4); }
};
struct PDL : Kind<dret::pdl::DocListIdxPDLPlain<S>> {
  static Index Make(S t_storage) { return Index(t_storage, 8, 4.0f); }
};
struct PDLOverRLCSA : Kind<dret::pdl::DocListIdxPDLPlain<S, A, RC, dret::backend::RLCSA<S, A::int_width>>> {
  static Index Make(S t_storage) { return Index(t_storage, 8, 4.0f); }
};
struct Sada : Kind<dret::rmq::DocListIdxRMQ<S, A, RC, dret::rmq::SadaCore<S>>> {};
struct SadaV : Kind<dret::rmq::DocListIdxRMQ<S, A, RC, dret::rmq::SadaValueCore<S>>> {};
struct Ilcp : Kind<dret::rmq::DocListIdxRMQ<S, A, RC, dret::rmq::IlcpCore<S>>> {};
struct IlcpV : Kind<dret::rmq::DocListIdxRMQ<S, A, RC, dret::rmq::IlcpValueCore<S>>> {};
struct Cilcp : Kind<dret::rmq::DocListIdxRMQ<S, A, RC, dret::rmq::CilcpCore<S>>> {};
struct CilcpV : Kind<dret::rmq::DocListIdxRMQ<S, A, RC, dret::rmq::CilcpValueCore<S>>> {};

// The families over a ready RLZ backend, as the benchmark makes them: a k-mer reference for GCDA, PDL
// and SADA, a random one for ILCP-V, the run-length DA for CILCP.
inline dret::rlz::Params KmerParams() {
  auto p = RlzParams(true);
  p.selection = dret::rlz::Selection::kKmer;
  p.k = 4;
  p.zero = true;
  return p;
}
inline dret::rlz::Params RleParams() {
  dret::rlz::Params p;
  p.selection = dret::rlz::Selection::kNone;
  return p;
}
struct GCDAOverRLZ : Kind<dret::gcda::DocListIdxGCDABackend<S, A, RC, RlzBackend>> {
  static Index Make(S t_storage) { return Index(t_storage, RlzBackend(t_storage, KmerParams()), 8, 4); }
};
struct PDLOverRLZ : Kind<dret::pdl::DocListIdxPDLPlain<S, A, RC, RlzBackend>> {
  static Index Make(S t_storage) { return Index(t_storage, RlzBackend(t_storage, KmerParams()), 8, 4.0f); }
};
template <typename TCore>
struct RmqOver : Kind<dret::rmq::DocListIdxRMQ<S, A, RC, TCore>> {
  using Index = dret::rmq::DocListIdxRMQ<S, A, RC, TCore>;
  static Index MakeWith(S t_storage, const dret::rlz::Params& t_p) {
    return Index(t_storage, TCore(t_storage, RlzBackend(t_storage, t_p)));
  }
};
using SadaRlzCore = dret::rmq::SadaCore<S, A::int_width, sdsl::rmq_succinct_sct<true>, sdsl::sd_vector<>, RlzBackend>;
using IlcpVRlzCore = dret::rmq::
    IlcpValueCore<S, A::int_width, sdsl::sd_vector<>, sdsl::rmq_succinct_sct<true>, sdsl::sd_vector<>, RlzBackend>;
using CilcpRlzCore = dret::rmq::
    CilcpCore<S, A::int_width, sdsl::sd_vector<>, sdsl::rmq_succinct_sct<true>, sdsl::sd_vector<>, RlzBackend>;
struct SadaOverRLZ : RmqOver<SadaRlzCore> {
  static Index Make(S t_storage) { return MakeWith(t_storage, KmerParams()); }
};
struct IlcpVOverRLZ : RmqOver<IlcpVRlzCore> {
  static Index Make(S t_storage) { return MakeWith(t_storage, RlzParams(true)); }
};
struct CilcpOverRLE : RmqOver<CilcpRlzCore> {
  static Index Make(S t_storage) { return MakeWith(t_storage, RleParams()); }
};

using Kinds = testing::Types<BruteRI,
                             BruteDA,
                             BruteSAPhi,
                             BruteRLCSA,
                             BruteRLZ,
                             BruteRLZD,
                             BruteRLE,
                             BruteGCDA,
                             GCDA,
                             GCDADiff,
                             GCDAOverDA,
                             GCDASepLists,
                             GCDALightLengths,
                             PDL,
                             PDLOverRLCSA,
                             Sada,
                             SadaV,
                             Ilcp,
                             IlcpV,
                             Cilcp,
                             CilcpV,
                             GCDAOverRLZ,
                             PDLOverRLZ,
                             SadaOverRLZ,
                             IlcpVOverRLZ,
                             CilcpOverRLE>;

template <typename TKind>
class StreamRoundTripTest : public BaseConfigTests<8> {
 protected:
  void SetUp() override {
    // Versions of one random reference, a few cut short: repetitive, with documents of different
    // lengths, so every family has runs, sampled nodes and lists to store.
    std::mt19937 rng(20261125);
    std::uniform_int_distribution<int> base(0, 3), pos(0, 199), coin(0, 9);
    std::string ref;
    for (int i = 0; i < 200; ++i) ref += "ACGT"[base(rng)];
    for (int d = 0; d < 20; ++d) {
      auto doc = ref;
      for (int k = 0; k < 5; ++k) doc[pos(rng)] = "ACGT"[base(rng)];
      if (coin(rng) < 3) doc = doc.substr(0, 100 + pos(rng) / 2);
      data_ += doc;
      data_ += '\1';
    }
    Init(data_);

    std::set<std::string> patterns;
    std::uniform_int_distribution<std::size_t> start(0, data_.size() - 1), len(1, 8);
    while (patterns.size() < 400) {
      auto p = data_.substr(start(rng), len(rng));
      if (p.find('\1') == std::string::npos) patterns.insert(p);
    }
    patterns_.assign(patterns.begin(), patterns.end());
  }

  template <typename TIndex>
  std::vector<std::vector<std::size_t>> Answers(const TIndex& t_index) const {
    std::vector<std::vector<std::size_t>> answers;
    for (const auto& p : patterns_) {
      std::vector<std::size_t> docs;
      t_index.Search(p, [&docs](std::size_t d) { docs.push_back(d); });
      std::sort(docs.begin(), docs.end());
      answers.push_back(std::move(docs));
    }
    return answers;
  }

  // The documents containing each pattern, by scanning them.
  std::vector<std::vector<std::size_t>> Truth() const {
    std::vector<std::string> docs;
    for (std::size_t b = 0, e; (e = data_.find('\1', b)) != std::string::npos; b = e + 1)
      docs.push_back(data_.substr(b, e - b));
    std::vector<std::vector<std::size_t>> answers;
    for (const auto& p : patterns_) {
      std::vector<std::size_t> in;
      for (std::size_t d = 0; d < docs.size(); ++d)
        if (docs[d].find(p) != std::string::npos) in.push_back(d);
      answers.push_back(std::move(in));
    }
    return answers;
  }

  std::string data_;
  std::vector<std::string> patterns_;
};

TYPED_TEST_SUITE(StreamRoundTripTest, Kinds);

TYPED_TEST(StreamRoundTripTest, LoadsWhatItSerialized) {
  dret::GenericStorage built_storage;
  auto built = TypeParam::Make(std::ref(built_storage));
  construct(built, this->config_);

  std::stringstream stream;
  const auto written = sdsl::serialize(built, stream);
  ASSERT_EQ(written, stream.str().size());

  // The stream alone: a load that reopened a cache file would fail now.
  std::filesystem::remove_all(this->tmp_dir_);

  dret::GenericStorage loaded_storage;
  auto loaded = TypeParam::Make(std::ref(loaded_storage));
  loaded.load(stream);
  EXPECT_EQ(static_cast<std::size_t>(stream.tellg()), written) << "the load did not read the stream to its end";

  std::stringstream again;
  sdsl::serialize(loaded, again);
  EXPECT_TRUE(again.str() == stream.str()) << "serializing the loaded index wrote other bytes";

  const auto answers = this->Answers(built);
  EXPECT_EQ(answers, this->Truth()) << "the built index does not list the documents of its patterns";
  EXPECT_EQ(this->Answers(loaded), answers);
  EXPECT_EQ(sdsl::size_in_bytes(loaded), written);  // not built's: the RLCSA's serialize reads its cache files
  const auto sizes_built = built.GetSizeReport();
  const auto sizes_loaded = loaded.GetSizeReport();
  ASSERT_EQ(sizes_loaded.size(), sizes_built.size());
  for (std::size_t i = 0; i < sizes_built.size(); ++i) {
    EXPECT_EQ(sizes_loaded[i].name, sizes_built[i].name);
    EXPECT_EQ(sizes_loaded[i].bytes, sizes_built[i].bytes) << sizes_built[i].name;
  }
}

}  // namespace
