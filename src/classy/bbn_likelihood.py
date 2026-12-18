"""A Cobaya likelihood for the primordial deuterium and helium-4 abundances.

Use it as ``likelihood: {classy.bbn_likelihood.BBN: null}`` with Cobaya's ``classy`` theory and
``YHe: network`` among its ``extra_args``: it compares the abundances of CLASS++'s BBN network,
the derived parameters ``D_H`` and ``Yp_nucleon``, with the measured primordial ones. Any option
below can be overridden in the input, e.g. ``{classy.bbn_likelihood.BBN: {use_helium: false}}``.

The measurements are those the Particle Data Group recommends (B.D. Fields, P. Molaro and
S. Sarkar, "Big-Bang Nucleosynthesis", Review of Particle Physics, revised August 2025):

* D/H = (25.08 +- 0.29) x 10^-6, the weighted mean of the 12 most precise quasar absorbers,
  its error scaled by S = 1.08 (their eq. 24.2);
* Y_p = 0.245 +- 0.003 (their eq. 24.3), helium as the baryon fraction in 4He, 4 n_He4 / n_b:
  the network's ``Yp_nucleon``, not ``YHe``, which is the mass fraction and 0.6% smaller.

Each prediction carries a theory error, added in quadrature as a fixed fraction of the measured
value, so that the Gaussian's normalisation does not depend on the parameters:

* D/H: 3%. The nuclear rates dominate it; the review notes that the d+d rates still leave the
  predictions less precise than the measurement. The network's REACLIB rates give 2.498e-5 at
  omega_b = 0.02242, where published codes and rate sets span 2.44-2.58e-5
  (docs/superpowers/specs/2026-09-06-bbn-nuclear-network-design.md); 3% is half that span.
* Y_p: 5e-4, for the network against PRIMAT and PArthENoPE, which differ from each other by
  2e-4, and for the neutron lifetime, which can instead be sampled as ``tau_n`` with a prior.

The likelihood is a Gaussian in each abundance; they are independent measurements.
"""
from cobaya.likelihood import Likelihood
from cobaya.log import LoggedError


class BBN(Likelihood):
    """Gaussian likelihood of the measured primordial D/H and Y_p against CLASS++'s network."""

    DH: float = 25.08e-6
    DH_error: float = 0.29e-6
    DH_theory_relative: float = 0.03
    Yp: float = 0.245
    Yp_error: float = 0.003
    Yp_theory: float = 5e-4
    use_deuterium: bool = True
    use_helium: bool = True

    def initialize(self):
        if not (self.use_deuterium or self.use_helium):
            raise LoggedError(self.log, "Both use_deuterium and use_helium are off: "
                                        "the likelihood would be empty.")
        self._dh_variance = self.DH_error ** 2 + (self.DH_theory_relative * self.DH) ** 2
        self._yp_variance = self.Yp_error ** 2 + self.Yp_theory ** 2

    def get_requirements(self):
        requirements = {}
        if self.use_deuterium:
            requirements["D_H"] = None
        if self.use_helium:
            requirements["Yp_nucleon"] = None
        return requirements

    def logp(self, **params_values):
        chi2 = 0.0
        if self.use_deuterium:
            chi2 += (self.provider.get_param("D_H") - self.DH) ** 2 / self._dh_variance
        if self.use_helium:
            chi2 += (self.provider.get_param("Yp_nucleon") - self.Yp) ** 2 / self._yp_variance
        return -0.5 * chi2
