#ifndef WIGNER_D_H
#define WIGNER_D_H

#include <array>

/**
 * The Wigner d-functions d^l_{mm'}(mu) for l = 0..lmax, as the lensing module needs them for its
 * correlation functions, at kChunk nodes mu at once. The result is stored as
 * d[l * kChunk + node]: the recurrences in l run across the nodes, which keeps the pipeline and
 * the vector lanes busy, and the sums over l that use them run across the nodes as well.
 * docs/superpowers/specs/2026-10-26-lensing-wigner-recursions-design.md
 */
namespace wigner {

/** nodes handled together */
constexpr int kChunk = 32;
using Nodes          = std::array<double, kChunk>;

/** d^l_{mm'} for m >= |m'| and lmax >= m; d must hold (lmax + 1) * kChunk values. */
void D(int m, int mp, const Nodes& mu, int lmax, double* d);

}  // namespace wigner

#endif  // WIGNER_D_H
