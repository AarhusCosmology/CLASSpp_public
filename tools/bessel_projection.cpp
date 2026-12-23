#include "bessel_projection.h"

#include <algorithm>
#include <stdexcept>

namespace {
/* Runs of up to this many nodes are treated as pairs: starting a run costs more than the index of
   a pair. */
constexpr int kMaxPairedRun = 8;
}  // namespace

void BesselNodes::Locate(const HyperInterpStruct& table, const double* x, int n) {
  if (table.K != 0) {
    throw std::logic_error("BesselNodes needs a table of flat Bessel functions");
  }
  const int nx      = table.x_size;
  const double xmin = table.x[0];
  const double xmax = table.x[nx - 1];

  /* x decreases, so the arguments inside the table are those from begin_ to end_ - 1 */
  begin_ = static_cast<int>(
      std::partition_point(x, x + n, [xmax](double value) { return value > xmax; }) - x);
  end_ = static_cast<int>(
      std::partition_point(x + begin_, x + n, [xmin](double value) { return value >= xmin; }) - x);
  position_.resize(n);
  z_.resize(n);
  const double inverse_dx = 1. / table.delta_x;
  for (int j = begin_; j < end_; j++) {
    /* the interval hyperspherical_Hermite_interpolation picks: right node clamped to [1, nx-1] */
    const double t = (x[j] - xmin) * inverse_dx;
    position_[j]   = std::min(nx - 2, static_cast<int>(t));
    z_[j]          = t - position_[j];
  }

  /* the runs of consecutive nodes in use */
  found_.clear();
  run_of_.resize(n);
  for (int j = end_ - 1; j >= begin_; j--) {
    const int left = position_[j];
    if (found_.empty() || (left >= found_.back().node + found_.back().size)) {
      found_.push_back({left, 2, 0});
    }
    Run& run   = found_.back();
    run.size   = std::max(run.size, left + 2 - run.node);
    run_of_[j] = static_cast<int>(found_.size()) - 1;
  }

  /* their places: the long runs, then the pairs */
  runs_.clear();
  size_ = 0;
  for (Run& run : found_) {
    if (run.size > kMaxPairedRun) {
      run.offset  = size_;
      size_      += run.size;
      runs_.push_back(run);
    }
  }
  pair_offset_ = size_;
  pair_node_.clear();
  for (Run& run : found_) {
    if (run.size <= kMaxPairedRun) {
      if (run.size % 2 != 0) { /* complete the last pair with an unused neighbour */
        run.size++;
        if (run.node + run.size > nx) {
          run.node--;
        }
      }
      run.offset  = size_;
      size_      += run.size;
      for (int i = 0; i < run.size; i += 2) {
        pair_node_.push_back(run.node + i);
      }
    }
  }
  inv_x_.resize(size_);
  for (const Run& run : found_) {
    for (int i = 0; i < run.size; i++) {
      inv_x_[run.offset + i] = table.cotK[run.node + i];
    }
  }
  for (int j = begin_; j < end_; j++) {
    const Run& run  = found_[run_of_[j]];
    position_[j]   += run.offset - run.node;
  }
}

void BesselProjection::Project(const HyperInterpStruct& table,
                               const BesselNodes& nodes,
                               const double* weight,
                               const double* a,
                               const double* b,
                               const double* c) {
  const int size  = nodes.size_;
  const double dx = table.delta_x;
  for (std::vector<double>& m : moment_) {
    m.assign(size, 0.);
  }
  double* w0 = moment_[0].data();
  double* w1 = moment_[1].data();
  double* w2 = moment_[2].data();
  double* w3 = moment_[3].data();
  for (int j = nodes.begin_; j < nodes.end_; j++) {
    const int i          = nodes.position_[j];
    const double s       = weight[j];
    const double z       = nodes.z_[j];
    const double omz     = 1. - z;
    const double h_left  = s * (1. + 2. * z) * omz * omz;
    const double h_right = s * z * z * (3. - 2. * z);
    const double g_left  = s * dx * z * omz * omz;
    const double g_right = -s * dx * z * z * omz;
    if (a) {
      w0[i]     += a[j] * h_left;
      w0[i + 1] += a[j] * h_right;
      w1[i]     += a[j] * g_left;
      w1[i + 1] += a[j] * g_right;
    }
    if (b) {
      w1[i]     += b[j] * h_left;
      w1[i + 1] += b[j] * h_right;
      w2[i]     += b[j] * g_left;
      w2[i + 1] += b[j] * g_right;
    }
    if (c) {
      w2[i]     += c[j] * h_left;
      w2[i + 1] += c[j] * h_right;
      w3[i]     += c[j] * g_left;
      w3[i + 1] += c[j] * g_right;
    }
  }

  has_lambda_ = (b != nullptr) || (c != nullptr);
  if (!has_lambda_) {
    phi_.swap(moment_[0]);
    dphi_.swap(moment_[1]);
    return;
  }
  /* the spherical Bessel equation and its derivative, with u = 1/x and lambda = l(l+1):
       Phi''  = -2u Phi' + (lambda u^2 - 1) Phi
       Phi''' = (2u - 4 lambda u^3) Phi + (6u^2 - 1 + lambda u^2) Phi' */
  phi_.resize(size);
  dphi_.resize(size);
  phi_lambda_.resize(size);
  dphi_lambda_.resize(size);
  for (int i = 0; i < size; i++) {
    const double u  = nodes.inv_x_[i];
    const double u2 = u * u;
    phi_[i]         = w0[i] - w2[i] + 2. * u * w3[i];
    phi_lambda_[i]  = u2 * (w2[i] - 4. * u * w3[i]);
    dphi_[i]        = w1[i] - 2. * u * w2[i] + (6. * u2 - 1.) * w3[i];
    dphi_lambda_[i] = u2 * w3[i];
  }
}

void BesselProjection::Clear(const BesselNodes& nodes) {
  has_lambda_ = false;
  phi_.assign(nodes.size_, 0.);
  dphi_.assign(nodes.size_, 0.);
}

void BesselProjection::Add(const BesselProjection& other) {
  const size_t size = phi_.size();
  for (size_t i = 0; i < size; i++) {
    phi_[i]  += other.phi_[i];
    dphi_[i] += other.dphi_[i];
  }
  if (!other.has_lambda_) {
    return;
  }
  if (!has_lambda_) {
    phi_lambda_  = other.phi_lambda_;
    dphi_lambda_ = other.dphi_lambda_;
    has_lambda_  = true;
    return;
  }
  for (size_t i = 0; i < size; i++) {
    phi_lambda_[i]  += other.phi_lambda_[i];
    dphi_lambda_[i] += other.dphi_lambda_[i];
  }
}

namespace {

/** One multipole's dot product over the pairs of nodes [first, end), for one or two sets of node
 *  weights. The sums are kept in several independent parts: with one, every pair would wait for the
 *  additions of the pair before it, and the indirect addressing keeps the compiler from splitting
 *  the sum itself. */
template <int kSets>
std::array<double, kSets> SumPairs(const int* pair,
                                   int first,
                                   int end,
                                   const double* phi,
                                   const double* dphi,
                                   const std::array<const double*, kSets>& w_y,
                                   const std::array<const double*, kSets>& w_dy) {
  constexpr int kUnroll              = 4;
  double part[kSets][kUnroll + 1][2] = {};
  auto add                           = [&](int m, int u) {
    const int i = pair[m];
    for (int set = 0; set < kSets; set++) {
      for (int side = 0; side < 2; side++) {
        part[set][u][side] += w_y[set][2 * m + side] * phi[i + side] +
                              w_dy[set][2 * m + side] * dphi[i + side];
      }
    }
  };
  int m = first;
  for (; m + kUnroll <= end; m += kUnroll) {
    for (int u = 0; u < kUnroll; u++) {
      add(m + u, u);
    }
  }
  for (; m < end; m++) {
    add(m, kUnroll);
  }
  std::array<double, kSets> sum{};
  for (int set = 0; set < kSets; set++) {
    for (const auto& p : part[set]) {
      sum[set] += p[0] + p[1];
    }
  }
  return sum;
}

}  // namespace

double BesselProjection::Integrate(const HyperInterpStruct& table,
                                   const BesselNodes& nodes,
                                   int index_l,
                                   int first_node) const {
  const size_t row   = static_cast<size_t>(index_l) * table.x_size;
  const double* phi  = table.phi.data() + row;
  const double* dphi = table.dphi.data() + row;
  double sum         = 0.;
  double sum_lambda  = 0.;

  for (const BesselNodes::Run& run : nodes.runs_) {
    const int skip = std::max(0, first_node - run.node);
    const int size = run.size - skip;
    if (size <= 0) {
      continue;
    }
    const double* y    = phi + run.node + skip;
    const double* dy   = dphi + run.node + skip;
    const double* w_y  = phi_.data() + run.offset + skip;
    const double* w_dy = dphi_.data() + run.offset + skip;
    if (has_lambda_) {
      const double* v_y  = phi_lambda_.data() + run.offset + skip;
      const double* v_dy = dphi_lambda_.data() + run.offset + skip;
      for (int i = 0; i < size; i++) {
        sum        += w_y[i] * y[i] + w_dy[i] * dy[i];
        sum_lambda += v_y[i] * y[i] + v_dy[i] * dy[i];
      }
    }
    else {
      for (int i = 0; i < size; i++) {
        sum += w_y[i] * y[i] + w_dy[i] * dy[i];
      }
    }
  }

  /* the pairs, from the first one that reaches first_node */
  const int* pair     = nodes.pair_node_.data();
  const int num_pairs = static_cast<int>(nodes.pair_node_.size());
  const int first     = static_cast<int>(
      std::partition_point(pair,
                           pair + num_pairs,
                           [first_node](int i) { return i + 1 < first_node; }) -
      pair);
  const double* w_y  = phi_.data() + nodes.pair_offset_;
  const double* w_dy = dphi_.data() + nodes.pair_offset_;
  if (has_lambda_) {
    const double* v_y   = phi_lambda_.data() + nodes.pair_offset_;
    const double* v_dy  = dphi_lambda_.data() + nodes.pair_offset_;
    const auto sums     = SumPairs<2>(pair, first, num_pairs, phi, dphi, {w_y, v_y}, {w_dy, v_dy});
    sum                += sums[0];
    sum_lambda         += sums[1];
  }
  else {
    sum += SumPairs<1>(pair, first, num_pairs, phi, dphi, {w_y}, {w_dy})[0];
  }
  const double l = table.l[index_l];
  return sum + l * (l + 1.) * sum_lambda;
}
