# Building the Bessel tables

**Status, 2026-12-30:** shipped with 27.0.2, together with the RECFAST change in the last section. All
numbers were measured on an M3 Pro (Apple clang, AC power) unless a tag says otherwise.

## Problem

The transfer module interpolates the (hyperspherical) Bessel functions in tables. In flat space there is one table. It
is kept between cosmologies by classy (`2026-10-26-bessel-table-cache-design.md`), but `./class` and the first
computation of a `Class` object build it, on one thread, ahead of the threaded loop. In curved space every
wavenumber below the flat approximation needs a table of its own. A profile showed [M]:

- LCDM on 10 threads: the table takes 27 of 114 ms. With HMcode and l = 6000 it takes about 140 of 367 ms.
- Omega_k = -0.01 on one thread: the backwards recurrence takes 40% of the run, after the first change below.

## What changed

Below the turning point the recurrence runs downwards from the highest multipole, and grows by hundreds of decades.

1. **Rescaling.** At every overflow all rows above were multiplied once more, which costs more than the recurrence
   itself at high l. The factors are now remembered, and one pass at the end applies their product.
2. **Start of the recurrence.** Every chunk of nodes started at the highest multipole of the table. Below
   `chi_at_phimin` a function is smaller than `hyper_phi_min_abs` and is neglected. A chunk now starts at the first
   multipole that is negligible at all of its nodes. The continued fraction that starts the recurrence holds at any
   l, so the other values do not change. The values left out are zero.
   - One more node is kept, so that the lower end of the interval that contains `chi_at_phimin` is always computed.
   - The limit is `chi_at_phimin` for a threshold 1e-10 times smaller. Some values further below are read all the same: in
     closed models beyond the equator, chi is folded back to pi - chi. For Omega_k = -0.5 the C_l agree to 5e-13 [M]
     (found in review).
3. **Threads.** The chunks are independent. The flat table is built by all threads, and is the same bit by bit for
   any number of them (at most one thread per chunk). The curved tables are built inside the threaded loop already.
4. **Curved space, flat functions rescaled:** chi / sin_K(chi) was computed for every multipole. It depends on the time
   only, and is stored with the other radial coordinates.

## Results

Whole runs in ms, before and after (medians of 3 interleaved runs of 3 loops each, cold table) [M]:

| run | 1 thread | 10 threads |
|---|---|---|
| LCDM + 0.06 eV | 445, 440 | 114, 88 |
| the same, 100*theta_s given | | 151, 126 |
| Omega_k = 0.02 | 1183, 811 | 233, 152 |
| Omega_k = -0.01 | 1796, 847 | 330, 154 |
| HMcode, l = 6000 | | 367, 224 |

A sampler with flat models keeps its table, and gains nothing from 1 to 3.

With the old RECFAST, the C_l of 16 models (flat, |Omega_k| from 1e-8 to 0.1 with both signs, tensors, number counts)
agree with the version before to 3e-11, except TE in curved space, which is up to 2e-9 of its size off at l = 2 for
scalars and 4e-8 for tensors [M]. That is rounding in the recurrence: without
change 2, eight models (seven of them curved, up to |Omega_k| = 0.1) give the same C_l to 1e-12, the last printed digit [M]. `unittests/tools/bessel_table_test.cpp` compares the tables, wherever they are
read, functions and derivatives, with the direct recurrence from the highest multipole (1e-14), and one thread with
several (equal).

## Rejected

- A chunk length fixed at compile time, or chunks of 8 or 32 nodes: no gain, or slower [M].
- Link-time and profile-guided optimisation of the library: less than 3%, and 11% slower in curved space for the
  latter [M].

## RECFAST

The recombination rates raise the same temperature to about 20 different powers per call, twice: for the matter
temperature and for the temperature of the upward rates, which are the same number whenever the gas is the colder one.
The powers now share their logarithms, and the second set is only computed when the temperatures differ.
Thermodynamics takes 6.7 instead of 8.0 ms [M]; shooting for theta_s repeats it about six times.

The rates are the same up to rounding. The perturbation evolver amplifies that: TT, EE and P(k) move by at most 2e-5 in
seven models, and C_l^TPhi by up to 2e-4 of its local size [M].
