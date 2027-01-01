#!/usr/bin/env python
"""Writes distortions/greens_function.dat from CosmoTherm's table of the thermalisation Green's
function (Jens Chluba, arXiv:1304.6120), as class_public v3 ships it in
external/distortions/Greens_data.dat.

    python scripts/make_distortions_greens_function.py Greens_data.dat distortions/greens_function.dat

Two things change: the 4190 frequencies become N_X, uniform in ln x, and the intensity is
divided by 2 (k T)^3/(h c)^2 at the table's own temperature, 2.726 K, which makes it a pure number.
The script refuses to write a file that does not reproduce the table to 1e-5, or that does not
conserve energy with the visibility exp(-(z/2e6)^2.5) that DistortionsModule uses.
"""
import sys

import numpy as np
from scipy.interpolate import CubicSpline

N_X = 150
X_MIN, X_MAX = 0.05, 39.
T_TABLE = 2.726  # K
Z_TH = 2.0e6
K_B, H_P, C = 1.380649e-23, 6.62607015e-34, 2.99792458e8


def integral(f, x):
    return np.sum((f[1:] + f[:-1]) / 2 * np.diff(x))


def main(source, target):
    with open(source) as file:
        rows = [np.array(line.split(), dtype=float) for line in file if line[0] != '#']
    z, t_first, t_last, drho = rows[1:5]
    data = np.array(rows[5:]).T
    x, green = data[0], data[1:-1]
    # the table is in 1e-18 W/(m^2 Hz sr) per 1e-8 of injected energy: 1e-26 per unit energy
    green = green * 1e-26 / (2 * (K_B * T_TABLE)**3 / (H_P * C)**2)

    # the energy in the tabulated distortion, relative to the injected energy
    energy = np.array([integral(g, x) for g in green]) / (np.pi**4 / 15)
    shift = ((t_last / t_first)**4 - 1) / drho
    total = np.exp(-(z / Z_TH)**2.5) * energy + shift
    assert np.abs(total - 1).max() < 2e-3, np.abs(total - 1).max()

    x_new = np.geomspace(X_MIN, X_MAX, N_X)
    green_new = np.array([CubicSpline(x, g)(x_new) for g in green])
    inside = (x >= X_MIN) & (x <= X_MAX)
    written = np.array([[float(f'{v:.6e}') for v in g] for g in green_new])
    back = np.array([CubicSpline(np.log(x_new), g)(np.log(x[inside])) for g in written])
    error = np.abs(back - green[:, inside]).max(axis=1) / np.abs(green[:, inside]).max(axis=1)
    assert error.max() < 1e-5, error.max()

    with open(target, 'w') as file:
        file.write(f"""# Green's function of the thermalisation of the CMB: the distortion today of an energy
# injection Delta rho/rho = 1 at redshift z, in units of 2 (k T_cmb)^3/(h c)^2.
# Made by scripts/make_distortions_greens_function.py from the table of CosmoTherm by
# Jens Chluba (arXiv:1304.6120), as distributed with class_public v3.
# To be multiplied by the visibility exp(-(z/z_th)^2.5), z_th = 2e6 for the table's cosmology.
# Number of redshifts, number of frequencies; the redshifts; the energy in the distortion
# relative to the injected energy, without the visibility; then one line per frequency
# x = h nu/(k T_cmb): x and the distortion for each redshift.
{len(z)} {N_X}
""")
        for row in (z, energy):
            file.write(' '.join(f'{v:.6e}' for v in row) + '\n')
        for i, x_i in enumerate(x_new):
            file.write(' '.join([f'{x_i:.8e}'] + [f'{v:.6e}' for v in green_new[:, i]]) + '\n')
    print(f'energy conserved to {np.abs(total - 1).max():.1e}, table reproduced to {error.max():.1e}')


if __name__ == '__main__':
    main(*sys.argv[1:])
