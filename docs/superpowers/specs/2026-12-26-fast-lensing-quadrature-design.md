# The default lensing mode as accurate as the full-sky one, and act_dr6.pre 1.8 times faster

**Status (2026-12-26):** built as described. Tags: `[M]` measured here, `[C]` the code says so, `[?]` open.

## Problem

`act_dr6.pre` took 3.3 s at l_max_scalars = 6327 on one thread, against 1.0 s with the defaults. `[M]`

| one thread, ms `[M]` | total | perturbations | transfer | lensing | rest |
|---|---|---|---|---|---|
| defaults | 1017 | 618 | 279 | 84 | 36 |
| act_dr6.pre until now | 3281 | 872 | 700 | 1642 | 67 |
| act_dr6.pre now | 1796 | 871 | 697 | 158 | 70 |
| CAMB 2.0.5, ACT's published settings | 5150 | | | | |

Half of it was `accurate_lensing = 1`: Gauss-Legendre over the whole sphere, with as many nodes as
multipoles. The preset kept it because the default mode was 2% wrong in lensed TT at 3500 < l < 5000.
CAMB does not do this step: its default mode stops at pi/32 and tapers the end of the range. `[C]`
Our default mode has the same spacing of nodes and stops at pi/16 without a taper. `[C]`

## Two errors of the default mode

1. **The cut at pi/16.** The lensed minus unlensed correlation function is small there but not zero, and
   a sharp cut rings in l. The last 0.03 rad are now weighted to zero with two continuous derivatives.
   Widths of 0.012 to 0.06 give the same result. `[M]`
2. **The sum at theta = 0.** The integrand is odd in theta and starts as theta^3, so an equidistant sum of
   spacing h is off by h^4 a/120 - h^6 b/252 + ... (Euler-Maclaurin): almost white noise, which shows where
   the C_l are smallest. Factors on the first five weights cancel the terms to theta^11. One to five
   corrected weights reduce the TT error at 3500 < l < 5000 as 1e-3, 4e-4, 2e-4, 8e-5, 4e-5. `[M]`

Largest relative error against `camb.correlations.lensed_cls` (full range, 2 l_max nodes) on the same
unlensed spectra, act_dr6.pre, one LambdaCDM point `[M]`:

| | ms | TT 1000-2500 | 2500-3500 | 3500-5000 | 5000-6000 | BB 2-30 | 30-1000 | 3500-5000 |
|---|---|---|---|---|---|---|---|---|
| default mode, before | 154 | 1e-4 | 1e-3 | 2e-2 | 3e-2 | 1e-2 | 4e-4 | 5e-3 |
| with the taper | 154 | 9e-6 | 1e-4 | 3e-3 | 8e-3 | 1e-2 | 5e-4 | 4e-3 |
| with the weights too | 151 | 2e-6 | 2e-6 | 4e-5 | 3e-4 | 1e-2 | 5e-4 | 9e-5 |
| accurate_lensing | 1573 | 7e-7 | 1e-6 | 3e-4 | 7e-3 | 2e-3 | 1e-4 | 8e-4 |
| ... num_mu_minus_lmax 4100 | 2604 | 7e-7 | 8e-7 | 2e-5 | 4e-5 | 2e-3 | 1e-4 | 3e-6 |

`accurate_lensing` aliases, because l_max + 70 nodes are too few. With the compiled defaults, whose
lensing headroom is shorter than that of act_dr6.pre, it is the less accurate mode from l ~ 0.4 l_max in
TT and l ~ 300 in BB; at l_max_scalars = 3000 it is 6e-3 off in TT and 0.12 in BB near the top, against
5e-5 and 9e-4 for the default mode. `[M]` It needs num_mu_minus_lmax of about l_max. Its defaults are left
as they are. What it is still good for is BB at l < 100, where the default mode is 1 to 2e-2 off at
l < 30 (before and after this change), growing with tau_reio.

The default mode has at least 32 nodes now. It had l_max/8, which for an unlensed l_max below 8
(delta_l_max = 0) was none: the run crashed, and up to 15 it returned the unlensed spectra. `[M]`

## On the data

Largest bias, in posterior sigma, of any combination of cosmological parameters, over 110 draws from the
posterior of Planck PR4 + ACT-lite + SPT-3G D1 lite + ACT DR6 lensing + DESI DR2 (l to 6327, halofit) `[M]`:

| | LambdaCDM | w0waCDM | ms |
|---|---|---|---|
| defaults, before and after | 0.177, 0.177 | 0.178, 0.178 | 1017 |
| act_dr6.pre with accurate_lensing | 0.106 | 0.103 | 3281 |
| **act_dr6.pre without** | **0.106** | **0.103** | **1796** |
| ... and without perturb_sampling_stepsize 0.05 | 0.152 | | 1539 |
| ... and without l_linstep 20 | 0.128 | | 1564 |
| ... and without radiation_streaming_trigger 240 | 0.109 | | 1725 |
| ... and without delta_l_max 1800 | 0.107 | | 1686 |
| ... and without nonlinear_min_k_max 10 | 0.106 | | 1679 |

The two lines that carry the preset are the time sampling and the l sampling.

## Left open

- The last three lines of the table cost 4 to 7% each and gain nothing on this posterior. They stay: the
  first two gained 0.03 sigma on ACT-lite at the two points of 2026-10-29, and the third is for dark
  acoustic oscillations.
- A better default for `num_mu_minus_lmax`.
- `[?]` CAMB's own bias at ACT's settings and l = 6327 was not measured.
- `[?]` A range of pi/32, CAMB's, halves the lensing stage (77 against 151 ms here), for BB 2e-3 off
  instead of 5e-4 at 30 < l < 1000.
