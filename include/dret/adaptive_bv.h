//
// Created by Dustin Cobas <dustin.cobas@gmail.com> on 12/22/26.
//
// A bitvector stored as an sdsl::sd_vector, or as an sdsl::rrr_vector when that takes at most half the space,
// chosen when it is built.
//
// The run heads of the ILCP family (doc_list/doc_list_rmq.h) go from 1% of the positions (CILCP on very
// repetitive collections) to about 90% (ILCP). An sd_vector takes about 2 + log(n/m) bits per one, so it is
// the smaller of the two when the ones are sparse and several times the larger when they are dense, where an
// rrr_vector stays near the zero-order entropy. But the select of an rrr_vector is slower, and the cores run it
// once per visited run: over the document array, taking whichever is the smaller made listing 2.5 times slower
// to save 1% of the index at a density of about 10% (laptop, 2026-12), against 1.3 times slower to save 20% of
// ILCP on Page. Hence the factor of two. One rule for every core and collection, instead of one encoding per
// core, compares them fairly.
//
// With rank and select of the ones, as the sdsl types (rank_1_type, select_1_type).
//

#pragma once

#include <cstddef>
#include <cstdint>
#include <istream>
#include <ostream>
#include <string>
#include <utility>

#include <sdsl/bit_vectors.hpp>
#include <sdsl/io.hpp>
#include <sdsl/structure_tree.hpp>
#include <sdsl/util.hpp>

namespace dret {

class AdaptiveBV {
 public:
  using size_type = std::size_t;
  using value_type = bool;
  using Sparse = sdsl::sd_vector<>;
  using Entropy = sdsl::rrr_vector<>;

  class rank_1_type;
  class select_1_type;

  AdaptiveBV() = default;

  explicit AdaptiveBV(const sdsl::bit_vector& t_bv) : sparse_(t_bv) {
    Entropy entropy(t_bv);
    is_sparse_ = sdsl::size_in_bytes(sparse_) < 2 * sdsl::size_in_bytes(entropy);
    if (!is_sparse_) {
      entropy_ = std::move(entropy);
      sparse_ = Sparse();
    }
  }

  bool IsSparse() const { return is_sparse_; }

  size_type size() const { return is_sparse_ ? sparse_.size() : entropy_.size(); }

  value_type operator[](size_type t_i) const { return is_sparse_ ? sparse_[t_i] : entropy_[t_i]; }

  size_type serialize(std::ostream& t_out,
                      sdsl::structure_tree_node* t_v = nullptr,
                      const std::string& t_name = "") const {
    auto child = sdsl::structure_tree::add_child(t_v, t_name, sdsl::util::class_name(*this));
    size_type written = sdsl::write_member(static_cast<uint8_t>(is_sparse_), t_out, child, "is_sparse");
    written += is_sparse_ ? sparse_.serialize(t_out, child, "sparse") : entropy_.serialize(t_out, child, "entropy");
    sdsl::structure_tree::add_size(child, written);
    return written;
  }

  void load(std::istream& t_in) {
    uint8_t is_sparse = 1;
    sdsl::read_member(is_sparse, t_in);
    is_sparse_ = is_sparse != 0;
    sparse_ = Sparse();
    entropy_ = Entropy();
    if (is_sparse_)
      sparse_.load(t_in);
    else
      entropy_.load(t_in);
  }

 private:
  // A support of either encoding: the one of the encoding in use answers.
  template <typename TSparse, typename TEntropy>
  class Support {
   public:
    using size_type = std::size_t;

    Support() = default;
    explicit Support(const AdaptiveBV* t_v) { set_vector(t_v); }

    [[gnu::always_inline]] size_type operator()(size_type t_i) const {
      return is_sparse_ ? sparse_(t_i) : entropy_(t_i);
    }

    void set_vector(const AdaptiveBV* t_v) {
      is_sparse_ = !t_v || t_v->is_sparse_;
      sparse_.set_vector(t_v && is_sparse_ ? &t_v->sparse_ : nullptr);
      entropy_.set_vector(t_v && !is_sparse_ ? &t_v->entropy_ : nullptr);
    }

    // The supports of both encodings keep nothing of their own: the samples are in the vectors.
    size_type serialize(std::ostream& t_out,
                        sdsl::structure_tree_node* t_v = nullptr,
                        const std::string& t_name = "") const {
      auto child = sdsl::structure_tree::add_child(t_v, t_name, sdsl::util::class_name(*this));
      sdsl::structure_tree::add_size(child, 0);
      (void)t_out;
      return 0;
    }

    void load(std::istream&, const AdaptiveBV* t_v = nullptr) { set_vector(t_v); }

   private:
    bool is_sparse_ = true;
    TSparse sparse_;
    TEntropy entropy_;
  };

  bool is_sparse_ = true;
  Sparse sparse_;
  Entropy entropy_;
};

class AdaptiveBV::rank_1_type
    : public AdaptiveBV::Support<sdsl::sd_vector<>::rank_1_type, sdsl::rrr_vector<>::rank_1_type> {
 public:
  using Support::Support;
};

class AdaptiveBV::select_1_type
    : public AdaptiveBV::Support<sdsl::sd_vector<>::select_1_type, sdsl::rrr_vector<>::select_1_type> {
 public:
  using Support::Support;
};

}  // namespace dret
