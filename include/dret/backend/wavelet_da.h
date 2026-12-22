//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 11/25/26.
//
// The document array in a wavelet tree, as a backend (backend/backend.h) that also counts: Rank(i, d),
// the occurrences of d in DA[0, i). Document frequencies use it (doc_freq/oracle.h): a document's
// frequency in [sp, ep) is Rank(ep, d) - Rank(sp, d). It also finds the documents of a range with their
// frequencies by itself (Documents). The 2020 frequency code's WT-DA, sdsl::wt_ap.
//

#pragma once

#include <algorithm>
#include <cstddef>
#include <string>
#include <vector>

#include <sdsl/construct.hpp>
#include <sdsl/int_vector.hpp>
#include <sdsl/io.hpp>
#include <sdsl/wavelet_trees.hpp>

#include "dret/backend/backend.h"
#include "dret/collection.h"
#include "dret/config.h"
#include "dret/fields.h"
#include "dret/index_base.h"
#include "dret/size_report.h"

namespace dret::backend {

template <typename TStorage = GenericStorage, uint8_t t_width = 8, typename TWt = sdsl::wt_ap<>>
class WaveletDA : public FieldsComponent<WaveletDA<TStorage, t_width, TWt>, TStorage, t_width> {
 public:
  using Base = FieldsComponent<WaveletDA, TStorage, t_width>;
  using typename Base::size_type;

  explicit WaveletDA(const TStorage& t_storage) : Base(t_storage) {}

  WaveletDA() = default;

  std::size_t operator()(std::size_t t_i) const { return static_cast<std::size_t>((*wt_)[t_i]); }

  template <typename TReport>
  void operator()(std::size_t t_b, std::size_t t_e, TReport& t_report) const {
    for (std::size_t i = t_b; i < t_e; ++i) t_report(static_cast<std::size_t>((*wt_)[i]));
  }

  template <typename F>
  void ExpandUntil(std::size_t t_b, std::size_t t_e, F&& t_f) const {
    for (std::size_t i = t_b; i < t_e; ++i)
      if (!t_f(static_cast<std::size_t>((*wt_)[i]))) return;
  }

  // The occurrences of t_doc in DA[0, t_i).
  std::size_t Rank(std::size_t t_i, std::size_t t_doc) const { return wt_->rank(t_i, t_doc); }

  // t_report(d, f) for every document d of DA[t_b, t_e), with its occurrences f there, once per document.
  // sdsl::interval_symbols does not take a wt_ap, but it takes the trees it is made of: the one over the classes of the
  // documents gives the classes of the range, each with its range in the tree of the class, which gives the
  // documents, as offsets in the class (a singleton class has no tree: its only document is the class).
  template <typename TReport>
  void Documents(std::size_t t_b, std::size_t t_e, TReport&& t_report) const {
    if (t_b >= t_e) return;
    const auto& char2class = wt_->*(&Parts::m_char2class);
    const auto& classes = wt_->*(&Parts::m_class);
    const auto& offsets = wt_->*(&Parts::m_offset);
    const std::size_t n_singletons = wt_->*(&Parts::m_singleton_class_cnt);

    // One more than the classes, and two at least: a range of two symbols writes two entries, equal or not.
    Interval<typename TWt::wt_byte_type> in_classes(n_singletons + offsets.size() + 2);
    in_classes.Find(classes, t_b, t_e);
    Interval<typename TWt::wt_int_type> in_class(0);
    for (std::size_t i = 0; i < in_classes.n; ++i) {
      const std::size_t cl = in_classes.symbols[i], b = in_classes.begin[i], e = in_classes.end[i];
      if (cl < n_singletons) {
        t_report(static_cast<std::size_t>(char2class.select(1, cl)), e - b);
        continue;
      }
      const auto& tree = offsets[cl - n_singletons];
      in_class.Reserve(std::min<std::size_t>(tree.sigma, e - b));
      in_class.Find(tree, b, e);
      for (std::size_t j = 0; j < in_class.n; ++j)
        t_report(static_cast<std::size_t>(char2class.select(in_class.symbols[j] + 1, cl)),
                 static_cast<std::size_t>(in_class.end[j] - in_class.begin[j]));
    }
  }

  std::size_t size() const { return wt_ ? wt_->size() : 0; }

 protected:
  friend Base;

  // The protected trees of sdsl::wt_ap, by pointer to member.
  struct Parts : TWt {
    using TWt::m_char2class;
    using TWt::m_class;
    using TWt::m_offset;
    using TWt::m_singleton_class_cnt;
  };

  // The distinct symbols of a range of a tree, and the range of each among its own occurrences.
  template <typename TTree>
  struct Interval {
    explicit Interval(std::size_t t_size) : symbols(t_size), begin(t_size), end(t_size) {}

    void Reserve(std::size_t t_size) {
      if (t_size <= symbols.size()) return;
      symbols.resize(t_size);
      begin.resize(t_size);
      end.resize(t_size);
    }

    void Find(const TTree& t_tree, std::size_t t_b, std::size_t t_e) {
      sdsl::interval_symbols(t_tree, t_b, t_e, n, symbols, begin, end);
    }

    typename TTree::size_type n = 0;
    std::vector<typename TTree::value_type> symbols;
    std::vector<typename TTree::size_type> begin, end;
  };

  template <typename TSelf>
  static auto Fields(TSelf& t_self) {
    return std::tuple{Item("wt", t_self.wt_, [](const JSON& k) { return k[conf::kDaWt].template get<std::string>(); })};
  }

  const TWt* wt_ = nullptr;
};

template <typename TStorage, uint8_t t_width, typename TWt>
void construct(WaveletDA<TStorage, t_width, TWt>& /*unused*/, Config& t_config) {
  EnsureDA<t_width>(t_config);
  const auto key = t_config.keys[conf::kDaWt].get<std::string>();
  if (sdsl::cache_file_exists<TWt>(key, t_config)) return;
  auto event = sdsl::memory_monitor::event(key);
  // The DA's file is a serialized int_vector (num_bytes 0).
  TWt wt;
  sdsl::construct(wt, sdsl::cache_file_name<sdsl::int_vector<>>(t_config.keys[conf::kDA].get<std::string>(), t_config), 0);
  sdsl::store_to_cache(wt, key, t_config, true);
}

}  // namespace dret::backend
