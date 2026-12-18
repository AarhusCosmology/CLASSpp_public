#include "bbn_dolgov.h"

#include <cmath>

namespace {

/** Fortran's SIGN(a, b): |a| with the sign of b. */
double Sign(double a, double b) {
  return b >= 0.0 ? std::fabs(a) : -std::fabs(a);
}

}  // namespace

double DolgovD1(double y1, double y2, double y3, double y4) {
  return std::fabs(y1 + y2 + y3 - y4) + std::fabs(y1 + y2 - y3 + y4) +
         std::fabs(y1 - y2 + y3 + y4) + std::fabs(-y1 + y2 + y3 + y4) -
         std::fabs(y1 + y2 - y3 - y4) - std::fabs(y1 - y2 - y3 + y4) -
         std::fabs(y1 - y2 + y3 - y4) - std::fabs(y1 + y2 + y3 + y4);
}

double DolgovD2(double y1, double y2, double y3, double y4) {
  const double p1p2m3m4 = y1 + y2 - y3 - y4;
  const double p1m2m3p4 = y1 - y2 - y3 + y4;
  const double p1m2p3m4 = y1 - y2 + y3 - y4;
  const double m1p2p3p4 = -y1 + y2 + y3 + y4;
  const double p1m2p3p4 = y1 - y2 + y3 + y4;
  const double p1p2m3p4 = y1 + y2 - y3 + y4;
  const double p1p2p3m4 = y1 + y2 + y3 - y4;
  const double p1p2p3p4 = y1 + y2 + y3 + y4;

  const double a_p1p2m3m4 = std::fabs(p1p2m3m4);
  const double a_p1m2p3m4 = std::fabs(p1m2p3m4);
  const double a_p1p2p3m4 = std::fabs(p1p2p3m4);
  const double a_p1m2m3p4 = std::fabs(p1m2m3p4);
  const double a_p1p2m3p4 = std::fabs(p1p2m3p4);
  const double a_p1m2p3p4 = std::fabs(p1m2p3p4);
  const double a_m1p2p3p4 = std::fabs(m1p2p3p4);
  const double a_p1p2p3p4 = std::fabs(p1p2p3p4);

  const double a = Sign(p1p2m3m4 * p1p2m3m4, p1p2m3m4) - Sign(p1p2p3m4 * p1p2p3m4, p1p2p3m4) -
                   Sign(p1p2m3p4 * p1p2m3p4, p1p2m3p4) + Sign(p1p2p3p4 * p1p2p3p4, p1p2p3p4);
  const double b = -Sign(m1p2p3p4 * m1p2p3p4, -m1p2p3p4) + Sign(p1m2p3m4 * p1m2p3m4, p1m2p3m4) +
                   Sign(p1m2m3p4 * p1m2m3p4, p1m2m3p4) - Sign(p1m2p3p4 * p1m2p3p4, p1m2p3p4);

  const auto cube = [](double v) { return v * v * v; };
  return -(cube(a_p1p2m3m4) + cube(a_p1m2p3m4) - cube(a_p1p2p3m4) + cube(a_p1m2m3p4) -
           cube(a_p1p2m3p4) - cube(a_p1m2p3p4) - cube(a_m1p2p3p4) + cube(a_p1p2p3p4) +
           6.0 * y1 * y2 *
               (a_p1p2m3m4 - a_p1m2p3m4 - a_p1p2p3m4 - a_p1m2m3p4 - a_p1p2m3p4 + a_p1m2p3p4 +
                a_m1p2p3p4 + a_p1p2p3p4) -
           3.0 * (y1 * (a + b) + y2 * (a - b))) /
         6.0;
}

double DolgovD3(double y1, double y2, double y3, double y4) {
  const double p1p2m3m4 = y1 + y2 - y3 - y4;
  const double p1m2m3p4 = y1 - y2 - y3 + y4;
  const double p1m2p3m4 = y1 - y2 + y3 - y4;
  const double m1p2p3p4 = -y1 + y2 + y3 + y4;
  const double p1m2p3p4 = y1 - y2 + y3 + y4;
  const double p1p2m3p4 = y1 + y2 - y3 + y4;
  const double p1p2p3m4 = y1 + y2 + y3 - y4;

  const double p123 = y1 + y2 + y3;
  const double p234 = y2 + y3 + y4;
  const double p12  = y1 + y2;
  const double p23  = y2 + y3;
  const double p34  = y3 + y4;
  const double m34  = y3 - y4;

  const double y1234 = y1 * y2 * y3 * y4;
  const double y12   = y1 * y2;
  const double y13   = y1 * y3;
  const double y23   = y2 * y3;
  const double y34   = y3 * y4;

  const double a_p1p2m3m4 = std::fabs(p1p2m3m4);
  const double a_p1m2p3m4 = std::fabs(p1m2p3m4);
  const double a_p1p2p3m4 = std::fabs(p1p2p3m4);
  const double a_p1m2m3p4 = std::fabs(p1m2m3p4);
  const double a_p1p2m3p4 = std::fabs(p1p2m3p4);
  const double a_p1m2p3p4 = std::fabs(p1m2p3p4);
  const double a_m1p2p3p4 = std::fabs(m1p2p3p4);

  const auto sq    = [](double v) { return v * v; };
  const auto cube  = [](double v) { return v * v * v; };
  const auto fifth = [](double v) { return v * v * v * v * v; };

  const double t1 =
      (fifth(y1) + fifth(y2) -
       5.0 * (sq(y1) * ((sq(y2) + sq(y3) + sq(y4)) * y1 + (cube(y2) + cube(y3) + cube(y4))) +
              sq(y2) * ((sq(y3) + sq(y4)) * y2 + (cube(y3) + cube(y4)))) +
       cube(p34) * (sq(y3) - 3.0 * y34 + sq(y4))) /
      30.0;
  const double t2 = (fifth(a_m1p2p3p4) - fifth(a_p1p2m3m4) - fifth(a_p1m2p3m4) + fifth(a_p1p2p3m4) -
                     fifth(a_p1m2m3p4) + fifth(a_p1p2m3p4) + fifth(a_p1m2p3p4)) /
                    120.0;
  const double t3 = (-6.0 * y1234 *
                         (a_m1p2p3p4 + a_p1m2m3p4 + a_p1p2p3m4 + a_p1m2p3m4 + a_p1p2m3p4 +
                          a_p1m2p3p4 + a_p1p2m3m4) +
                     cube(a_m1p2p3p4) * (y34 + y2 * p34 - y1 * p234) +
                     cube(a_p1m2m3p4) * (y1 * (p23 - y4) - y23 + y4 * p23) +
                     cube(a_p1p2p3m4) * (y12 + y23 + y13 - y4 * p123) +
                     cube(a_p1m2p3m4) * (y2 * m34 + y34 + y1 * (y2 - m34)) +
                     cube(a_p1p2m3p4) * (-y2 * m34 - y34 + y1 * (y2 - m34)) +
                     cube(a_p1m2p3p4) * (y34 - y2 * p34 + y1 * (p34 - y2)) +
                     cube(a_p1p2m3m4) * (y2 * p34 - y34 + y1 * (p34 - y2))) /
                    6.0;
  const double t4 =
      (Sign(sq(p1p2m3m4), p1p2m3m4) *
           (cube(y1) + cube(y2) + 3.0 * y1 * (sq(y2) + sq(y3) + sq(y4) + 6.0 * (y34 - p34 * y2)) -
            cube(p34) +
            3.0 * (y2 * (sq(y3) + sq(y4) + 6.0 * y34) - sq(y2) * p34 + sq(y1) * (y2 - p34))) +
       Sign(sq(p1p2m3p4), p1p2m3p4) * (-cube(p1p2m3p4) + 12.0 * (y12 * m34 + p12 * y34)) +
       Sign(sq(p1m2p3p4), p1m2p3p4) * (-cube(p1m2p3p4) + 12.0 * (y12 * p34 + (y2 - y1) * y34)) +
       Sign(sq(p1p2p3m4), p1p2p3m4) *
           (3.0 * ((sq(y2) + 6.0 * y23 + sq(y3)) * y4 - (p23 - y4) * sq(y1) - p23 * sq(y4) -
                   (sq(y2) + 6.0 * y23 + sq(y3) + sq(y4) - 6.0 * p23 * y4) * y1) +
            cube(y4) - cube(y1) - cube(p23)) +
       Sign(sq(p1m2m3p4), p1m2m3p4) *
           (3.0 * ((sq(y2) + 6.0 * y23 + sq(y3)) * y4 - (p23 - y4) * sq(y1) - p23 * sq(y4) +
                   (sq(y2) + 6.0 * y23 + sq(y3) + sq(y4) - 6.0 * p23 * y4) * y1) +
            cube(y1) + cube(y4) - cube(p23)) +
       Sign(sq(p1m2p3m4), p1m2p3m4) *
           (3.0 * (-(sq(y3) - 6.0 * y34 + sq(y4)) * y2 - (y2 - m34) * sq(y1) + m34 * sq(y2) +
                   (sq(y2) - 6.0 * m34 * y2 + sq(y3) + sq(y4) - 6.0 * y34) * y1) +
            cube(y1) - cube(y2) + cube(m34)) +
       Sign(sq(m1p2p3p4), -m1p2p3p4) *
           (3.0 * ((sq(y3) + 6.0 * y34 + sq(y4)) * y2 + p234 * sq(y1) + p34 * sq(y2) -
                   (sq(y2) + 6.0 * p34 * y2 + sq(y3) + sq(y4) + 6.0 * y34) * y1) +
            cube(y2) - cube(y1) + cube(p34))) /
      24.0;
  return t1 + t2 + t3 + t4;
}

void DolgovPi2Annihilation(double y1,
                           double y2,
                           double y3,
                           double y4,
                           double e3,
                           double e4,
                           double* pi2_14,
                           double* pi2_13) {
  const double e1 = y1;
  const double e2 = y2;
  const double t  = e1 * e2 * e3 * e4 * DolgovD1(y1, y2, y3, y4) + DolgovD3(y1, y2, y3, y4);
  *pi2_14 = 2.0 * (t + e2 * e3 * DolgovD2(y1, y4, y2, y3) + e1 * e4 * DolgovD2(y2, y3, y1, y4));
  *pi2_13 = 2.0 * (t + e1 * e3 * DolgovD2(y2, y4, y1, y3) + e2 * e4 * DolgovD2(y1, y3, y2, y4));
}

void DolgovPi2Scattering(double y1,
                         double y2,
                         double y3,
                         double y4,
                         double e2,
                         double e4,
                         double* pi2_14,
                         double* pi2_12) {
  const double e1 = y1;
  const double e3 = y3;
  const double t  = e1 * e2 * e3 * e4 * DolgovD1(y1, y2, y3, y4) + DolgovD3(y1, y2, y3, y4);
  *pi2_14 = 2.0 * (t + e2 * e3 * DolgovD2(y1, y4, y2, y3) + e1 * e4 * DolgovD2(y2, y3, y1, y4));
  *pi2_12 = 2.0 * (t - e1 * e2 * DolgovD2(y3, y4, y1, y2) - e3 * e4 * DolgovD2(y1, y2, y3, y4));
}

double DolgovPi1Annihilation(double y1, double y2, double y3, double y4) {
  return y1 * y2 * DolgovD1(y1, y2, y3, y4) - DolgovD2(y1, y2, y3, y4);
}

double DolgovPi1Scattering(double y1, double y2, double y3, double y4) {
  return y1 * y3 * DolgovD1(y1, y2, y3, y4) + DolgovD2(y1, y3, y2, y4);
}
