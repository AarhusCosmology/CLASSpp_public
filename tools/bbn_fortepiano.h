#pragma once

/** @file bbn_fortepiano.h A neutrino stage from FortEPiaNO's save_BBN output.
 *
 *  Design: docs/superpowers/specs/2026-12-17-bbn-neutrino-stage-design.md
 *
 *  FortEPiaNO, by Stefano Gariazzo, Pablo F. de Salas and Sergio Pastor
 *  (arXiv:1905.11290; https://github.com/ggariazzo/fortepiano_public, GPL-3 with two
 *  extra conditions), follows the neutrino density matrices on a momentum grid through
 *  decoupling. With save_BBN = T it writes what a BBN code needs as four files in its
 *  output folder (sources/output.f90, sources/config.f90):
 *
 *    y_grid.dat            the comoving momenta y = a p, one per line
 *    BBN.dat               x, z, w, the neutrinos' comoving energy density and, from
 *                          v1.4.0 on, its derivative in x
 *    rho_tot.dat           x, the comoving energy density of all the radiation and, in a
 *                          build with LOW_REHEATING, that plus the decaying scalar's
 *    nuDens_diag1_BBN.dat  x, z and the electron-neutrino occupation f(y_j) itself
 *
 *  with x = m_e a, z = a T_gamma and w FortEPiaNO's comoving neutrino temperature, which
 *  the stage stores the spectrum against. Its a is in MeV^-1 and its comoving densities
 *  are a^4 rho, so they are a BbnStageSamples's own; rho_tot includes the QED correction
 *  and, if FortEPiaNO was built with them, the muons. With the scalar the last column of
 *  rho_tot.dat is the one that sets H. No code of FortEPiaNO's is used here: only its
 *  output format.
 *
 *  A low-reheating run starts colder than its maximum: the decaying scalar heats the
 *  photons first. The network's clock is a falling T_gamma, so the rows before the
 *  maximum are dropped. The stage is continued past its last row by free streaming,
 *  which a scalar that is still there would break, so that is refused.
 *
 *  This reads a finished run, for validation and comparison. A sampled run needs a
 *  stage per point, computed in memory. */

#include <string>

#include "bbn_stage.h"

/** The stage in `folder`. Refuses a missing file, a malformed number, files that
 *  disagree on their rows or on x, and a scalar that has not decayed by the last row;
 *  the stage's own checks follow when it is built. */
BbnStageSamples ReadFortepianoBbnOutput(const std::string& folder);

/** One number as Fortran writes it. Besides C's forms that is a D exponent, and the
 *  E17.9 edit descriptor's three-digit exponent, which drops the letter:
 *  "1.000000000-120" is 1e-120. */
double ParseFortranDouble(const std::string& token);
