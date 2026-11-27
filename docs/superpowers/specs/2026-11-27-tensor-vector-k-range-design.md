# The k range of the tensor and vector CMB C_l's reaches l_max + 1500 (2026-11-27)

**Status 2026-11-27:** built on branch `perturbations/tensor-vector-k-range` (issue #512). It changes the default
tensor and vector spectra; scalars are bit-identical. Evidence tags: [M] measured here, [C] stated by the code.
Harness: `benchmarks/tensor_krange/` (`krun.py`; the scans below are `scan.py`, `cut_scan.py`, `curved_vec.py`,
`issue_table.py`, `combo.py`, `timing_ab.py`, `verify.py`, each with its `.out`).

## Problem

The scalar CMB transfer functions are computed up to k_max tau0 = max(1.8 l_max, l_max + 2500) since 2026-10-27
(`2026-10-27-cmb-k-range-design.md`). Tensors and vectors kept k_max tau0 = 1.8 l_max [C], 900 at the default
l_max_tensors = l_max_vectors = 500. For tensors that is too short. The source of the gravitational waves is not
damped like the scalar one, so the tail of the Bessel functions above l (j_l(x) ~ 1/x for x > l) carries power at
k tau0 of several l. At the defaults (r = 0.1, flat), against the same l_max with no transfer cuts and k_max tau0 =
l_max + 40000 [M]:

| | l = 200 | 300 | 400 |
|---|---|---|---|
| BB | 1e-2 | 3e-2 | 8e-2 |
| TT | 4e-4 | 7e-3 | 2e-2 |
| EE | 6e-3 | 1e-2 | 6e-2 |

The C_l's therefore depend on l_max far below it: BB at l = 300 asked for up to 500 is 2.5% below BB asked for up to
2000 [M]. Curved space (Omega_k = +-0.05) is the same [M]. Vector EE ('iso') at l_max_vectors = 500 is up to 5% off at
l <= 450 and 8% at l = 500 [M].

The reference is converged: k_max tau0 = l_max + 20000 and + 40000 agree to 5e-5 at l <= 500 [M]. Tensor TT at
l > 1000 converges slowly in k (1e-3 at l = 2000 between those two), but nothing below uses it.

## Two error sources, one of them l_max-independent

The transfer module zeroes Delta_l(q) for q > l/r_a(tau_rec) + delta_k [C], with class_public's tensor margins
delta_k = 0.2 (T), 0.25 (E) and 0.1/Mpc (B). With r_a ~ 13900 Mpc that is l + 1400 in k tau0 for B. Past that k range
the cut, not the range, sets the error, and the cut does not depend on l_max: the errors at l <= 500 are the same for
l_max = 500 and 1000 [M, `cut_scan.py`]. BB against the margin, at a wide k range [M]:

| delta_k_T_b | BB l = 200 | 300 | 400 | 500 |
|---|---|---|---|---|
| 0.1 (default) | 1e-3 | 2e-3 | 6e-3 | 1e-2 |
| 0.2 | 1e-4 | 2e-4 | 6e-4 | 1e-3 |
| 0.3 | 2e-5 | 5e-5 | 1e-4 | 3e-4 |

The vector cuts (1.0/Mpc) never bind: vector sources die off at high k, and every vector spectrum is within 1.4e-4 at
k_max tau0 = l_max + 1500 and within 1e-6 at l_max + 2500, flat or curved, 'iso' or 'oct' [M].

## Approach

k_max tau0 = max(`k_max_tau0_over_l_max` l_max, l_max + margin) for tensors and for vectors, with their own margins
`k_max_tau0_above_l_max_tensors` = `k_max_tau0_above_l_max_vectors` = 1500. 1500 is where the k range reaches the
default B cut at l_max, so tensor BB is then limited by the cut alone. 0 restores the old range exactly (bit for bit
against master [M]).

At l_max_tensors = 500 (k_max tau0 900 -> 2000) [M]:

| | l = 200 | 300 | 400 |
|---|---|---|---|
| BB | 1e-3 | 2e-3 | 6e-3 |
| TT | 4e-5 | 4e-4 | 8e-4 |
| EE | 3e-4 | 6e-4 | 3e-3 |

Asked for up to 500 against up to 2000, the C_l's now agree at l <= 400 to 7e-5 (BB), 7e-4 (TT) and 2.4e-3 (EE),
against 7%, 2% and 6% on master [M, `verify.py`]. In the top 10% of l_max two things are left. One is the spline in l:
different l_max put the sampled multipoles elsewhere. With `l_linstep = 5` tensor BB agrees to 5e-6 at every l, and the
open- and closed-space 'oct' vectors to 5e-5 (13% in closed-space vector TT at l = 450 with the default step, on master
too) [M]. The step is the user's choice and stays as it is. The other is the k range of TT and EE, which at l ~ l_max
stops short of their cuts (l + 2800 and l + 3500): with `l_linstep = 5`, 2.6e-3 and 4.3e-3 at the top [M].

Cost, master against this change, interleaved, minimum of 9, AC power [M, `timing_ab.py`]:

| run (defaults) | 1 thread | 8 threads |
|---|---|---|
| lensed s + t (l_max_scalars 2500) | 0.669 -> 0.802 s (+20%) | 0.191 -> 0.224 s (+17%) |
| t only | +72% | +48% |
| v only ('iso') | +53% | +39% |

Tensors were already 30% of a one-thread s + t run. Of the tensor time, 70% is the perturbations, whose high-k modes
cost more each [M].

## Alternatives

* **Margin 2500 with the B cut at 0.18** (the cut then matches the range; raising it alone costs 2% once the range is
  there). Tensor BB 1e-4 / 3e-4 / 8e-4 at l = 200 / 300 / 400, TT 2e-4 and EE 1e-4 at l = 300, for +46% (1 thread) and
  +32% (8 threads) on the lensed s + t run [M]. Not taken: it buys another factor 10 at l >= 200, where the tensor BB of
  r = 0.1 is 9% of the lensing BB at l = 200 and 1.5% at l = 400 [M], for more than twice the cost. At l <= 100, where the
  recombination bump carries most of the information on r, BB is within 7.5e-5 at 1500 and was within 5.3e-4 on
  master [M]. Anyone who needs it can set both knobs.
* **The scalars' knob for all modes** (`k_max_tau0_above_l_max` = 2500): the cost of the alternative above, with BB
  still at the cut. It would also tie the tensor range to scalar precision studies.
* **The k range derived from the transfer cuts** (l_max/r_a + the largest delta_k): exact by construction, but it
  follows E's 0.25 (l_max + 3500, +77% / +54%) and the vectors' 1.0 (l_max + 13900), which no spectrum needs.
* **A coarser k step for tensors** (`k_step_sub` 0.08 -> 0.12 at l_max + 2500): TT at l = 300 went from 2e-4 to 3e-3
  for 18% of the tensor time. Not a win [M].
* **Leave it and document it**: tensor BB stays 1-3% low at l = 200-300 at the defaults.

## What does not change

* Scalars: the scalar k list is untouched, and the scalar-only C_l's are bit-identical (LCDM, and with a 0.06 eV
  neutrino and mPk) [M]. The shared k_max that bounds the primordial table [C] grows only if l_max_tensors or
  l_max_vectors + 1500 exceeds the scalar range, i.e. for l_max_tensors or l_max_vectors above l_max_scalars + 1000.
* The transfer cuts and the l sampling.

## Verification

* `test_tensor_and_vector_cls_do_not_depend_on_l_max` (python/test_class.py): tensor and vector TT, EE, BB asked for up
  to 500 and up to 1000 agree at l <= 300 to 1e-3. Here: 3.5e-4 (tensor EE) and 1.3e-5 (vector EE); on master 2.5e-2
  (tensor BB) and 1.3e-2 (vector EE) [M].
* `python/test_vectors.py` passes. Of `test_class.py -m "not test_scenario"`, the three comparisons against the local,
  stale classyref fail as on master (`test_tensor_massive_ncdm_matches_reference`, `test_dcdm_dr_matches_reference`,
  `test_theta_s_shooting_matches_reference`); the tensor one also differs by design against a current master (TT 7% at
  l = 491, 3e-6 at l <= 100).
* PR CI (`TEST_LEVEL=2`, `COMPARE_OUTPUT_REF`, rtol 3e-3 on C_l against master): 1008 of the 1512 scenarios have
  tensors, 576 of them with tCl or pCl. Those that compute tensor C_l's differ by design, by up to 7% near l_max_tensors.
* The date presets: `pre/precision_pre_2026_11_27.pre` restores the old range, and the earlier ones pin it.
