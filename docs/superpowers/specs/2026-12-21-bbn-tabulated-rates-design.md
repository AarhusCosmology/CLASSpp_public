# Tabulated nuclear rates, and d(p,gamma)He3 after LUNA (2026-12-21)

**Status 2026-12-21:** built as described on branch `bbn/tabulated-rates`. Evidence tags: [M]
measured here, [C] the code or the source file says so, [P] from the literature or another
code's output, not re-measured, [?] no evidence. This overrides, in
`2026-09-06-bbn-nuclear-network-design.md`: section 4, where the rate file holds REACLIB fits
only (it now holds fits or tables); the D/H, He3/H and Li7/H rows of its status header and of
section 7, which were measured with `bbn/rates_reaclib.dat` and still hold for that file; and
the default of `bbn_rates_file`.

**The default rate file is `bbn/rates_primat2024.dat`** (decided by Steen Hannestad, 21
December 2026). It gives D/H = 2.437e-5 and `bbn/rates_pis2020.dat` 2.510e-5 at omega_b =
0.02242 [M]. The first is the default because it is one published set: each of its rates is a
published table copied row for row, and with it the network agrees with PRIMAT and PRyMordial
to 0.1% in D/H [M]. The second is a mixture of three rates from PArthENoPE and nine from
PRIMAT. The two d+d evaluations are both published, so the default does not settle which is
right: work that uses D/H as a constraint should run both files, or say that its theory error
covers the 3% between them.

## Why

`YHe = network` read `bbn/rates_reaclib.dat`, the JINA REACLIB fits. Two things were wrong
with it for deuterium.

* **d(p,gamma)He3 was from before LUNA.** The fit is that of Descouvemont et al. (2004). The
  evaluation of Moscoso et al. (2021), which includes the LUNA measurement of Mossa et al.
  (2020), is 7 to 12% higher between T9 = 0.3 and 2 [M: table below]. With the old rate D/H
  is 2.59% higher [M].
* **A REACLIB fit is a second step after the evaluation, and a lossy one.** The recent
  evaluations are published as tables of the rate at 60 temperatures. The fits of d(d,n)He3
  and d(d,p)t carry the label of the same publication as the tables (Gomez Inesta et al. 2017)
  and are 1 to 2% below them at T9 = 1 [M]; D/H is 0.32% higher for it [M].

Ratio of the fits of `rates_reaclib.dat` to the tables of `rates_primat2024.dat` [M:
`BbnRates::Forward` of the two files]:

| reaction | REACLIB label | table | T9 = 0.1 | 0.3 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|---|---|
| n(p,g)d | an06 | Ando et al. 2006 | 1.000 | 1.000 | 1.000 | 1.000 | 1.001 |
| d(p,g)he3 | de04 | Moscoso et al. 2021 | 0.964 | 0.935 | 0.925 | 0.912 | 0.893 |
| d(d,n)he3 | gi17 | Gomez Inesta et al. 2017 | 1.007 | 1.008 | 0.998 | 0.983 | 0.988 |
| d(d,p)t | go17 | Gomez Inesta et al. 2017 | 1.002 | 1.007 | 1.001 | 0.989 | 0.990 |
| he3(n,p)t | de04 | Descouvemont et al. 2004 | 0.998 | 1.002 | 1.002 | 0.996 | 0.996 |
| t(d,n)he4 | de04 | de Souza et al. 2019 | 0.980 | 1.003 | 0.959 | 0.987 | 1.006 |
| he3(d,p)he4 | de04 | de Souza et al. 2019 | 1.002 | 0.965 | 0.970 | 0.975 | 1.006 |
| he3(he4,g)be7 | cd08 | Iliadis et al. 2016 | 0.986 | 0.981 | 0.985 | 0.997 | 1.001 |
| t(he4,g)li7 | de04 | Descouvemont et al. 2004 | 0.981 | 0.988 | 1.003 | 1.026 | 1.029 |
| be7(n,p)li7 | db18 | de Souza et al. 2020 | 1.178 | 1.134 | 1.128 | 1.083 | 1.011 |
| li7(p,he4)he4 | de04 | Descouvemont et al. 2004 | 1.003 | 0.998 | 1.014 | 1.081 | 1.061 |
| t(p,g)he4 | cf88 | Serpico et al. 2004 | 1.036 | 1.000 | 0.973 | 0.954 | 0.993 |

Where the two columns name different publications the difference is a newer evaluation. Where
they name the same one it is the fit, as far as the labels can be trusted: we did not compare
the REACLIB fits with the 2004 paper itself [?].

## What is built

**Tables in the rate file.** A line of the file is now one of

```
<reaction> <label> a0 a1 a2 a3 a4 a5 a6        one REACLIB set; sets of a reaction sum
<reaction> <label> table <T9> <rate>           one point of a tabulated rate
```

`BbnRates` joins the points of a reaction by the natural cubic spline of ln(rate) in ln(T9)
and evaluates it in `Forward`. Everything else is as before: reverse rates by detailed balance
from the forward rate, matching by name, and the ceiling at T9 = 10, above which a tabulated
rate is held at its value there, as a fit is.

The constructor refuses a reaction given both by sets and by a table, a table with fewer than
four points, with temperatures that do not increase, with a rate that is not positive, or that
ends below T9 = 10. `Forward` throws below the first point of a table. A table is not
extrapolated downwards: a charged-particle rate falls like exp(-c / T9^(1/3)) there, which no
continuation of a spline in ln(T9) follows. The shipped tables start at T9 = 0.001, and the
network stops at `bbn_T9_final` = 0.01.

**Two new rate files**, written by `scripts/gen_bbn_rate_tables.py` from a checkout of PRIMAT
(github.com/CyrilPitrou/primat, commit 6f7e568), which holds both sets:

* `bbn/rates_primat2024.dat`, the new default of `bbn_rates_file`. The twelve key reactions
  as the tables of `generate_rates/BBNRatesAC2024.dat`, the compilation PRIMAT uses (A. Coc,
  2024), copied row for row: 60 temperatures from T9 = 0.001 to 10. The publications are in
  the table above and in the header of the file. Its d(p,g)he3 is Moscoso et al. (2021) up to
  T9 = 4 and Coc et al. (2015) above; its two d+d rates are Gomez Inesta et al. (2017) up to
  T9 = 2 and Coc et al. (2015) above [C: the comments of the compilation; P: the caption of
  table 3 of Gomez Inesta et al.].
* `bbn/rates_pis2020.dat`. The same, with d(p,g)he3, d(d,n)he3 and d(d,p)t of PArthENoPE 3.0
  in its default choice PIS2020 (Pisanti et al. 2021; the fits are in appendix A of Gariazzo
  et al. 2022). PRIMAT's authors evaluated them on a fine grid from the Fortran source of
  PArthENoPE; the script resamples that onto the 60 temperatures and refuses to write the file
  unless the spline returns the fine grid to 1e-4 over 0.01 <= T9 <= 2. It does so to 5e-5
  [M]. PArthENoPE's fits end at T9 = 4 with a kink, which the spline rounds: the error is
  3e-4 at T9 = 2.5, 7e-3 at 4 and 2e-2 above [M]. Deuterium is in equilibrium there.

The two reactions of Li6, which neither set has among its twelve, keep their REACLIB fits,
copied line by line from `bbn/rates_reaclib.dat`. That file is unchanged and still selectable.

**The numbers are the published ones.** Thirteen rows of table 4 of Moscoso et al. (2021) and
fourteen rows of each column of table 3 of Gomez Inesta et al. (2017), read from the arXiv
versions (2109.00049, 1710.01647) on 21 December 2026, against the file: the d+d rows are
identical, and d(p,g)he3 differs in one row, 1.580e-3 against the paper's 1.579e-3 at
T9 = 0.01 [M]. Nine of these rows are in `bbn_rates_test`. The other nine reactions were not
compared with their papers [?].

## Measured

All at omega_b = 0.02242 and tau_n = 879.4 s, with the weak rates of master and the default
(averaged) neutrinos [M: `SolveBbn`, `bbn_solver_test`'s `test_rate_files`].

| rate file | D/H | He3/H | Li7/H | 4 Y_He4 |
|---|---|---|---|---|
| `rates_reaclib.dat` (old default) | 2.5088e-5 | 1.0369e-5 | 4.857e-10 | 0.246751 |
| `rates_primat2024.dat` (default) | 2.4369e-5 | 1.0389e-5 | 5.540e-10 | 0.246790 |
| `rates_pis2020.dat` | 2.5103e-5 | 1.0469e-5 | 5.409e-10 | 0.246672 |

**Against the codes whose rates these are.** With the twelve reactions only, PRIMAT gives
2.4371e-5, 1.0401e-5 and 5.561e-10 and PRyMordial 2.4348e-5, 1.0386e-5 and 5.554e-10 [P: both
run here on 21 December 2026]. `rates_primat2024.dat` is within 0.1% of both in D/H, 0.1% in
He3/H and 0.4% in Li7/H. With the REACLIB fits the same comparison was 2.9% off in D/H and
13% in Li7/H. PArthENoPE 3.0 gives 2.51e-5 (Gariazzo et al. 2022) and 2.5096e-5 from its
public source [P]; `rates_pis2020.dat` gives 2.5103e-5. That agreement is closer than it has
a right to be, since nine of the twelve rates and the weak rates are not PArthENoPE's.

**Which reaction does what** [M: `rates_primat2024.dat` with single reactions replaced]:

| replaced in `rates_primat2024.dat` | D/H | change |
|---|---|---|
| nothing | 2.4369e-5 | |
| d(p,g)he3 by PIS2020 | 2.4379e-5 | +0.04% |
| d(d,n)he3 by PIS2020 | 2.4676e-5 | +1.26% |
| d(d,p)t by PIS2020 | 2.4775e-5 | +1.67% |
| both d+d by PIS2020 | 2.5093e-5 | +2.97% |
| d(p,g)he3 by the REACLIB fit (before LUNA) | 2.5001e-5 | +2.59% |
| both d+d by the REACLIB fits | 2.4448e-5 | +0.32% |

So the two evaluations of d(p,g)he3 after LUNA agree, to 0.8% in the rate and 0.04% in D/H,
and the 3% between PRIMAT's and PArthENoPE's deuterium is the two d+d rates: PIS2020 is 3%
(d(d,n)) and 6% (d(d,p)) below Gomez Inesta et al. at T9 = 1 [M]. The old default sat at
PArthENoPE's value by accident: its d(p,g)he3 from before LUNA raised D/H by as much as
PArthENoPE's d+d rates do.

**Helium.** The three files are within 1.2e-4 of each other in 4 Y_He4 [M]. The default moves
by +3.9e-5.

**The spline.** For a smooth charged-particle rate tabulated at the 60 temperatures it is off
by 1.8e-5 at worst over 0.01 <= T9 <= 10 and by 4.4e-6 below T9 = 0.5 [M: `bbn_rates_test`].
PRIMAT joins the same points by a cubic interpolation in the same variables [C: its
`convert_ac2024_rates.py`].

**After a low reheating** [M: CLASS with `bbn_neutrinos = density_matrix`, tau_n = 878.4 s,
`write bbn`]. Change from the standard case of the same file:

| rate file | D/H, standard | D/H at T_RH = 2.93 MeV | at 3.98 MeV | 4 Y_He4 at 2.93 MeV | at 3.98 MeV |
|---|---|---|---|---|---|
| `rates_reaclib.dat` | 2.5075e-5 | -8.44% | -3.04% | +0.00819 | +0.00400 |
| `rates_primat2024.dat` | 2.4357e-5 | -8.62% | -3.11% | +0.00819 | +0.00400 |
| `rates_pis2020.dat` | 2.5090e-5 | -8.60% | -3.10% | +0.00818 | +0.00400 |

The two table files agree on the decrease of D/H to 0.02 percentage points, and the REACLIB
fits gave 0.19 points less of it at 2.93 MeV. Helium's shift does not depend on the file. On
the same histories PRyMordial gives -8.54% and -3.10% and PRIMAT -8.37% and -3.00%, both with
PRIMAT's rates [P: `2026-12-21-bbn-weak-rate-corrections-design.md`].

**Cost.** A solve takes 46 to 47 ms with either table file against 42 to 46 ms with the fits
[M: 20 solves each, three values of tau_n; the spread is the measurement's].

## Alternatives rejected

* **Refitting the tables in REACLIB form,** which would have left the reader alone. Fitted to
  the 51 points between T9 = 0.01 and 10, one set is off by 0.2 to 6% at worst, depending on
  the reaction, two sets by 2e-5 to 3% and three sets by 1e-5 to 3e-3 [M]. Three sets are 21
  parameters for 51 points, and d(p,g)he3 needs them to reach 1e-3. A fit of our own between
  the paper and the code is also one more thing to check.
* **All twelve reactions from PArthENoPE 3.0.** Its other nine rates are piecewise fits with
  kinks between T9 = 0.04 and 2.5; a spline through 60 points is off by up to 20% next to them
  [M]. They lower D/H by about 0.4% [P: PRIMAT with all twelve of PArthENoPE's rates gives
  2.5012e-5, 2.6% above its own, where the three alone give 3.0% here].
* **Keeping the REACLIB file as the default.** It is the one file of the three with a
  d(p,g)he3 rate from before LUNA.

## Not done

* **Which of the two d+d evaluations is right,** see the top. How much the limit on T_RH
  depends on the rate file is not measured [?]: a low reheating lowers D/H, and the default
  already starts 0.9 sigma below the measurement of `bbn_likelihood.py` with its 3% theory
  error, where `rates_pis2020.dat` starts on it.
* **The rates' uncertainties.** Both sources tabulate them; the files do not carry them.
* **More reactions.** PRyMordial with its full network instead of the twelve reactions: D/H
  +0.007%, Y_p +7e-6, He3/H -0.05%, Li7/H -1.0% [P: run here on 21 December 2026].
* **The weak-rate corrections** of `2026-12-21-bbn-weak-rate-corrections-design.md` are on
  another branch. They raise D/H by 0.075% and Y_p by 3.4e-4 [P: that spec], and both branches
  raise the version to 26.8.0, so the second to be merged needs another number.

## Files

* `tools/bbn_rates.h`, `tools/bbn_rates.cpp`: table lines, their checks, the spline.
* `bbn/rates_primat2024.dat`, `bbn/rates_pis2020.dat`: new, generated.
* `scripts/gen_bbn_rate_tables.py`: their generator.
* `include/precision.h`: the default of `bbn_rates_file`.
* `unittests/tools/bbn_rates_test.cpp`: the spline, the guards, nine published rows, and the
  three files through the old tests of positivity and of the ceiling.
* `unittests/tools/bbn_solver_test.cpp`: `test_rate_files`. The other tests stay on the
  REACLIB file, with which their numbers were measured.
* `explanatory.ini`, `pyproject.toml` (26.8.0).
