#ifndef BESSEL_PROJECTION_H
#define BESSEL_PROJECTION_H

#include <array>
#include <vector>

#include "hyperspherical.h"

/**
 * Line-of-sight integrals in flat space, with the sum over times done before the sum over
 * multipoles.
 *
 * A flat transfer function is a sum over the sampled times,
 *
 *   Delta_l = sum_j s_j [A_j j_l(x_j) + B_j j_l'(x_j) + C_j j_l''(x_j)],   x_j = q (tau0 - tau_j),
 *
 * with j_l and its derivatives interpolated by cubic Hermite polynomials between the nodes of a
 * table. Where x_j falls between the nodes, the interpolation weights there, s_j, A_j, B_j and C_j
 * are the same for every multipole. So the sum over j is done once, onto the nodes, and what is
 * left for each multipole is a dot product of those node weights with its row of the table,
 *
 *   Delta_l = sum_i [(p_i + l(l+1) q_i) j_l(x_i) + (r_i + l(l+1) t_i) j_l'(x_i)],
 *
 * where j_l'' and j_l''' at the nodes have been written in terms of j_l and j_l' with the
 * spherical Bessel equation. It is the same quadrature and the same interpolant in another order,
 * so the result is the same up to rounding.
 * docs/superpowers/specs/2026-12-23-transfer-bessel-projection-design.md
 */

/**
 * The table nodes used by a set of arguments, and their places in the packed weight arrays.
 *
 * Where the times are dense compared to the nodes (recombination) the nodes used are consecutive,
 * and the dot product runs over whole stretches of the table. Where they are sparse (late times,
 * large q) every time uses two nodes of its own. The packed arrays hold the long runs first and
 * then the rest as pairs of neighbours.
 */
class BesselNodes {
 public:
  /** Locate x[n-1], ..., x[0], given in decreasing order as the times of a transfer sampling
      are. Arguments outside the table contribute nothing. */
  void Locate(const HyperInterpStruct& table, const double* x, int n);

  int size() const {
    return size_;
  } /**< number of packed nodes */

 private:
  friend class BesselProjection;
  struct Run {
    int node; /**< first node of the run in the table */
    int size;
    int offset; /**< its position in the packed arrays */
  };
  std::vector<Run> found_;     /**< work space: all runs, in increasing order */
  std::vector<Run> runs_;      /**< the runs longer than kMaxPairedRun */
  std::vector<int> pair_node_; /**< the left nodes of the pairs, in increasing order */
  int pair_offset_ = 0;        /**< packed position of the first pair */
  int size_        = 0;
  std::vector<int> run_of_; /**< work space: the run of x[j] */
  int begin_ = 0;           /**< the x[j] inside the table have begin_ <= j < end_ */
  int end_   = 0;
  std::vector<int> position_; /**< packed position of the node left of x[j] */
  std::vector<double> z_;     /**< (x[j] - left node) / spacing */
  std::vector<double> inv_x_; /**< 1/x at the packed nodes */
};

/** The node weights p, q, r and t of one set of sources. */
class BesselProjection {
 public:
  /** Project sum_j weight[j] (a[j] Phi + b[j] Phi' + c[j] Phi'')(x[j]) onto the nodes. A
      null pointer stands for a coefficient that is zero at every time. */
  void Project(const HyperInterpStruct& table,
               const BesselNodes& nodes,
               const double* weight,
               const double* a,
               const double* b,
               const double* c);

  /** The projection of nothing, to Add() others to. */
  void Clear(const BesselNodes& nodes);
  /** Add the projection of other sources onto the same nodes. */
  void Add(const BesselProjection& other);

  /** The integral for the multipole index_l of the table, over the nodes from first_node on. */
  double Integrate(const HyperInterpStruct& table,
                   const BesselNodes& nodes,
                   int index_l,
                   int first_node) const;

 private:
  bool has_lambda_ = false;                   /**< are q and t nonzero? */
  std::vector<double> phi_;                   /**< p */
  std::vector<double> dphi_;                  /**< r */
  std::vector<double> phi_lambda_;            /**< q */
  std::vector<double> dphi_lambda_;           /**< t */
  std::array<std::vector<double>, 4> moment_; /**< weights of Phi and its first three derivatives */
};

#endif  // BESSEL_PROJECTION_H
