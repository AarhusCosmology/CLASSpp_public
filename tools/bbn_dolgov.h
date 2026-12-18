#pragma once

/** @file bbn_dolgov.h The angular integrals of a 2 -> 2 weak process, done analytically.
 *
 *  Design: docs/superpowers/specs/2026-12-18-density-matrix-stage-design.md
 *
 *  After the angles of a 2 -> 2 collision integral with four-fermion matrix elements are
 *  integrated, the momenta y1..y4 (comoving, |p| a) appear only through three functions
 *  (Dolgov, Hansen and Semikoz, hep-ph/9703315):
 *
 *    D1(a,b,c,d) =  16/pi int dl/l^2 sin(la) sin(lb) sin(lc) sin(ld)
 *    D2(a,b,c,d) = -16/pi int dl/l^4 [la cos(la) - sin(la)] [lb cos(lb) - sin(lb)] sin(lc) sin(ld)
 *    D3(a,b,c,d) =  16/pi int dl/l^6 prod_{i=a..d} [li cos(li) - sin(li)]
 *
 *  The closed forms are FortEPiaNO's (Gariazzo, de Salas and Pastor, sources/interactions.f90,
 *  after Phys. Rev. D 94, 033009, appendix D), ported term by term: N_eff depends on every
 *  one of them, and bbn_dolgov_test checks each against its defining integral. The Pi
 *  functions combine them into the kinematic weights of neutrino-electron scattering and
 *  annihilation (FortEPiaNO's notes, section "Collision integrals"). */

double DolgovD1(double y1, double y2, double y3, double y4);
double DolgovD2(double y1, double y2, double y3, double y4);
double DolgovD3(double y1, double y2, double y3, double y4);

/** Pi_2 of annihilation nu(y1) nu(y2) -> e(y3) e(y4), with E3 and E4 the electrons' energies:
 *  pi2_14 = Pi_2(y1, y4) and pi2_13 = Pi_2(y1, y3). */
void DolgovPi2Annihilation(double y1,
                           double y2,
                           double y3,
                           double y4,
                           double e3,
                           double e4,
                           double* pi2_14,
                           double* pi2_13);

/** Pi_2 of scattering nu(y1) e(y2) -> nu(y3) e(y4), with E2 and E4 the electrons' energies:
 *  pi2_14 = Pi_2(y1, y4) and pi2_12 = Pi_2(y1, y2). */
void DolgovPi2Scattering(double y1,
                         double y2,
                         double y3,
                         double y4,
                         double e2,
                         double e4,
                         double* pi2_14,
                         double* pi2_12);

/** Pi_1(y1, y2) of annihilation and Pi_1(y1, y3) of scattering. */
double DolgovPi1Annihilation(double y1, double y2, double y3, double y4);
double DolgovPi1Scattering(double y1, double y2, double y3, double y4);
