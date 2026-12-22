//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/22/26.
//
// The wavelet tree on the document array alone: it finds the documents of [sp, ep), and the frequency of
// each is the length of the range it is left with in the document's leaf (Gagie, Navarro and Puglisi,
// "New algorithms on wavelet trees and applications to information retrieval"). No listing structure and
// no oracle; the tree is the one the cores with WtRankOracle use, the same file (backend/wavelet_da.h).
//

#pragma once

#include <cstddef>
#include <tuple>

#include "dret/backend/wavelet_da.h"
#include "dret/collection.h"
#include "dret/config.h"
#include "dret/doc_freq/frequencies.h"
#include "dret/doc_list/doc_index.h"
#include "dret/fields.h"
#include "dret/index_base.h"

namespace dret::freq {

template <typename TStorage, uint8_t t_width, typename TBackend = backend::WaveletDA<TStorage, t_width>>
class WaveletCore : public FieldsComponent<WaveletCore<TStorage, t_width, TBackend>, TStorage, t_width> {
 public:
  using Base = FieldsComponent<WaveletCore, TStorage, t_width>;

  explicit WaveletCore(const TStorage& t_storage) : Base(t_storage), backend_(t_storage) {}

  WaveletCore() = default;

  // A frequency sink gets every document with its frequency; a listing one, every document.
  template <typename TSink>
  void Query(std::size_t t_sp, std::size_t t_ep, std::size_t /*t_m*/, TSink& t_sink) const {
    backend_.Documents(t_sp, t_ep, [&t_sink](std::size_t d, std::size_t f) {
      if constexpr (requires { t_sink.Weighted(d, f); })
        t_sink.Weighted(d, f);
      else
        t_sink.Position(d);
    });
  }

  std::size_t n_doc() const { return n_doc_; }

  const TBackend& backend() const { return backend_; }

 protected:
  friend Base;

  // The structures, in the order they are serialized and read back (dret/fields.h).
  template <typename TSelf>
  static auto Fields(TSelf& t_self) {
    return std::tuple{Part("get_doc", t_self.backend_), NDoc(t_self.n_doc_)};
  }

  TBackend backend_;
  std::size_t n_doc_ = 0;
};

template <typename TStorage, uint8_t t_width, typename TBackend>
void construct(WaveletCore<TStorage, t_width, TBackend>& t_core, Config& t_config) {
  EnsureCollection<t_width>(t_config);
  EnsureNDoc<t_width>(t_config);
  auto backend = t_core.backend();
  construct(backend, t_config);
}

template <typename TStorage, uint8_t t_width, typename TBackend>
struct ComputesFrequencies<WaveletCore<TStorage, t_width, TBackend>> : std::true_type {};

// The r-index for the range, then the wavelet tree.
template <typename TStorage, typename TAlphabet, typename TCountIdx>
using DocFreqIdxWT = DocIndex<TStorage, TAlphabet, TCountIdx, WaveletCore<TStorage, TAlphabet::int_width>>;

}  // namespace dret::freq
