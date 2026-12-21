#!/usr/bin/env python3
"""Generate the tabulated BBN rate files, bbn/rates_primat2024.dat and bbn/rates_pis2020.dat.

The twelve reactions that decide the light-element abundances are published as tables of
N_A<sigma v> against T9, and a seven-parameter REACLIB fit of such a table is a second,
lossy step: the d+d fits of bbn/rates_reaclib.dat sit 1 to 2% from the tables of the same
publication, and its d(p,g)he3 is from before LUNA (see
docs/superpowers/specs/2026-12-21-bbn-tabulated-rates-design.md). So the two files written
here carry the tables themselves, as lines `<reaction> <label> table <T9> <rate>`, which
tools/bbn_rates.cpp joins by a natural cubic spline of ln(rate) in ln(T9).

Source of the numbers: a checkout of PRIMAT (github.com/CyrilPitrou/primat), which holds
both sets in one place.

  * generate_rates/BBNRatesAC2024.dat is the compilation PRIMAT itself uses (A. Coc, 2024),
    on the 60 temperatures between T9 = 0.001 and 10 that the original papers tabulate.
    Its rows are copied, not interpolated. They make bbn/rates_primat2024.dat.
  * primat/data/nuclear/tables/<reaction>/<reaction>_parthenope3.0.txt are the rates of
    PArthENoPE 3.0 with its default choice PIS2020, evaluated by PRIMAT's authors from the
    Fortran source of PArthENoPE on a fine grid. bbn/rates_pis2020.dat takes the three
    deuterium reactions, d(p,g)he3, d(d,n)he3 and d(d,p)t, from there and the other nine
    from the compilation: these three are where the two codes' predictions of D/H part.
    They are resampled onto the same 60 temperatures, and the script refuses to write the
    file if the spline through those points does not return the fine grid to `--tolerance`
    over 0.01 <= T9 <= 2. PArthENoPE's fits end at T9 = 4 with a kink, which a spline
    rounds and which is felt down to T9 = 2.5 (3e-4); deuterium is in equilibrium there.

    Only these three: PArthENoPE's other rates are piecewise fits with kinks between
    T9 = 0.04 and 2.5, which no smooth table through 60 points follows (errors up to 20%),
    and they do not move D/H or Y_p.

The two reactions of Li6 are not in either set and keep their REACLIB fits, copied line by
line from bbn/rates_reaclib.dat.

Usage:
    python3 scripts/gen_bbn_rate_tables.py --primat /path/to/primat
"""

import argparse
import pathlib
import subprocess
import sys

import numpy as np
from scipy.interpolate import CubicSpline

# CLASS++ name, name in BBNRatesAC2024.dat, folder of PRIMAT's tables.
REACTIONS = [
    ("n(p,g)d", "n + p > d + g", "n_p__d_g"),
    ("d(p,g)he3", "d + p > He3 + g", "d_p__He3_g"),
    ("d(d,n)he3", "d + d > He3 + n", "d_d__He3_n"),
    ("d(d,p)t", "d + d > t + p", "d_d__t_p"),
    ("he3(n,p)t", "He3 + n > t + p", "He3_n__t_p"),
    ("t(d,n)he4", "t + d > a + n", "t_d__a_n"),
    ("he3(d,p)he4", "He3 + d > a + p", "He3_d__a_p"),
    ("he3(he4,g)be7", "He3 + a > Be7 + g", "He3_a__Be7_g"),
    ("t(he4,g)li7", "t + a > Li7 + g", "t_a__Li7_g"),
    ("be7(n,p)li7", "Be7 + n > Li7 + p", "Be7_n__Li7_p"),
    ("li7(p,he4)he4", "Li7 + p > a + a", "Li7_p__a_a"),
    ("t(p,g)he4", "t + p > a + g", "t_p__a_g"),
]
KEPT_AS_REACLIB = ["he4(d,g)li6", "li6(p,he4)he3"]

# Reference tag of BBNRatesAC2024.dat -> (label written to the file, publication).
PRIMAT_SOURCES = {
    "And06": ("an06", "Ando et al. 2006, PRC 74, 025809"),
    "Moscoso2021": ("mo21", "Moscoso et al. 2021, ApJ 923, 49 (with LUNA, Mossa et al. 2020); "
                            "T9 > 4 from Coc et al. 2015"),
    "Gom17": ("gi17", "Gomez Inesta, Iliadis & Coc 2017, ApJ 849, 134; T9 > 2 from Coc et al. 2015"),
    "Ser04": ("se04", "Serpico et al. 2004, JCAP 12, 010"),
    "deSouza19a": ("ds19a", "de Souza, Boston, Coc & Iliadis 2019, PRC 99, 014619"),
    "deSouza19b": ("ds19b", "de Souza, Iliadis & Coc 2019, ApJ 872, 75"),
    "DAACV04": ("de04", "Descouvemont et al. 2004, ADNDT 88, 203"),
    "Ili16": ("il16", "Iliadis et al. 2016, ApJ 831, 107"),
    "deSouza2020": ("ds20", "de Souza, Kiat, Coc & Iliadis 2020, ApJ 894, 134"),
}
# The reactions bbn/rates_pis2020.dat takes from PArthENoPE 3.0, and what they are.
PIS2020_REACTIONS = ["d(p,g)he3", "d(d,n)he3", "d(d,p)t"]
PIS2020_REFERENCE = "Pisanti et al 2020 (PIS2020, default)"
PIS2020_SOURCE = ("pi20", "PArthENoPE 3.0, default PIS2020: Pisanti et al. 2021, JCAP 04, 020; fits in "
                          "Gariazzo et al. 2022, CPC 271, 108205, appendix A")

HEADER = """\
# CLASS++ BBN forward reaction rates: {title}
#
# A line is one of
#   <reaction> <label> a0 ... a6            one REACLIB seven-parameter set; sets sum:
#       lambda = sum_sets exp( a0 + a1/T9 + a2/T9^(1/3) + a3*T9^(1/3)
#                                + a4*T9 + a5*T9^(5/3) + a6*ln(T9) )
#   <reaction> <label> table <T9> <rate>    one point of a tabulated rate, joined by a
#       natural cubic spline of ln(rate) in ln(T9)
#
# Units: two-body reactions  N_A<sigma v>  [cm^3 mol^-1 s^-1]
#
# REVERSE RATES ARE NOT IN THIS FILE and have no syntax here. They are
# derived by detailed balance in tools/bbn_rates.cpp from the nuclide
# degeneracies and masses in tools/bbn_nuclides.h, so that editing this
# file cannot break thermodynamic consistency.
#
# A reaction the code knows about but which is missing here is a fatal error, as
# is a reaction named here that the code does not know about, and a reaction given
# both by sets and by a table. Above T9 = 10 a rate is held at its value there.
#
# Weak n <-> p rates and free neutron decay are deliberately absent: they
# come from phase-space integrals normalized to the tau_n input.
#
# GENERATED by scripts/gen_bbn_rate_tables.py -- do not hand-edit; regenerate.
# Source: {source}
#
# Rate sources by label:
{labels}#
"""


def read_compilation(path):
    """The blocks of BBNRatesAC2024.dat: name -> (reference tag, rows of T9, rate)."""
    out, cur = {}, None
    for line in open(path, encoding="latin-1"):
        if line.startswith("*-"):
            cur = {"ref": None, "rows": []}
            out[line[2:].split(";")[0].strip()] = cur
        elif cur is None:
            continue
        elif line.startswith("*%"):
            if cur["ref"] is None:
                cur["ref"] = line[2:].strip()
        elif not line.startswith(("!", "#", "*", "=")):
            parts = line.replace("D", "E").split()
            if len(parts) == 3:
                try:
                    cur["rows"].append((float(parts[0]), float(parts[1])))
                except ValueError:
                    pass
    return out


def read_reaclib_lines(path, names):
    """The lines of the REACLIB file for `names`, and the header's source of each label."""
    lines, sources = [], {}
    for line in open(path):
        if line.startswith("#   ") and len(line.split()) > 2:
            sources[line.split()[1]] = " ".join(line.split()[2:])
        elif not line.startswith("#") and line.split() and line.split()[0] in names:
            lines.append(line.rstrip("\n"))
    return lines, sources


def spline_error(t9, rate, t9_fine, rate_fine, t9_max):
    """Largest relative difference over 0.01 <= T9 <= t9_max between the fine table and the natural
    cubic spline of ln(rate) in ln(T9) through (t9, rate): what tools/bbn_rates.cpp evaluates."""
    spline = CubicSpline(np.log(t9), np.log(rate), bc_type="natural")
    use = (t9_fine >= 0.01) & (t9_fine <= t9_max)
    return np.max(np.abs(np.exp(spline(np.log(t9_fine[use]))) / rate_fine[use] - 1.0))


def write(path, title, source, tables, labels, reaclib_lines):
    with open(path, "w") as f:
        label_text = "".join(f"#   {lab:6s} {src}\n" for lab, src in sorted(labels.items()))
        f.write(HEADER.format(title=title, source=source, labels=label_text))
        f.write(f"# {'reaction':<16s} {'label':<7s} {'':<6s}{'T9':>10s}{'rate':>16s}\n")
        for name, label, t9, rate in tables:
            for t, r in zip(t9, rate):
                f.write(f"  {name:<16s} {label:<7s} table {t:10.4f}{r:16.6e}\n")
        f.write(f"# {'reaction':<16s} {'label':<7s}"
                + "".join(f"{'a' + str(i):>16s}" for i in range(7)) + "\n")
        for line in reaclib_lines:
            f.write(line + "\n")
    print(f"wrote {path} ({len(tables)} tables, {len(reaclib_lines)} REACLIB sets)")


def main():
    here = pathlib.Path(__file__).parent.parent
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--primat", type=pathlib.Path, required=True, help="a checkout of PRIMAT")
    ap.add_argument("--output-dir", type=pathlib.Path, default=here / "bbn")
    ap.add_argument("--tolerance", type=float, default=1.0e-4,
                    help="largest error of the 60-point spline of a PArthENoPE rate, 0.01 <= T9 <= 2")
    args = ap.parse_args()

    try:
        commit = subprocess.run(["git", "-C", str(args.primat), "rev-parse", "--short", "HEAD"],
                                capture_output=True, text=True, check=True).stdout.strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        commit = "unknown"
    origin = f"PRIMAT (github.com/CyrilPitrou/primat, commit {commit})"

    reaclib_lines, reaclib_sources = read_reaclib_lines(here / "bbn" / "rates_reaclib.dat", KEPT_AS_REACLIB)
    kept_labels = {}
    for line in reaclib_lines:
        label = line.split()[1]
        kept_labels[label] = reaclib_sources.get(label.rstrip("nr"), "see JINA REACLIB") + " (REACLIB fit)"
    if {line.split()[0] for line in reaclib_lines} != set(KEPT_AS_REACLIB):
        sys.exit("bbn/rates_reaclib.dat does not hold the two Li6 reactions")

    # 1. PRIMAT's compilation, row for row.
    compilation = read_compilation(args.primat / "generate_rates" / "BBNRatesAC2024.dat")
    tables, labels, grid = [], dict(kept_labels), None
    for name, block_name, _ in REACTIONS:
        block = compilation[block_name]
        label, publication = PRIMAT_SOURCES[block["ref"]]
        t9, rate = np.array(block["rows"]).T
        if len(t9) != 60 or t9[0] != 0.001 or t9[-1] != 10.0 or np.any(np.diff(t9) <= 0) or np.any(rate <= 0):
            sys.exit(f"{name}: unexpected table in BBNRatesAC2024.dat")
        if grid is None:
            grid = t9
        elif not np.allclose(grid, t9, rtol=1e-12):
            sys.exit(f"{name}: its temperatures differ from those of the other reactions")
        tables.append((name, label, t9, rate))
        labels[label] = publication
    write(args.output_dir / "rates_primat2024.dat",
          "the compilation of PRIMAT (BBNRatesAC2024.dat),\n# as tables, for the twelve key reactions.",
          f"generate_rates/BBNRatesAC2024.dat of {origin};\n#         the two Li6 reactions from "
          "bbn/rates_reaclib.dat",
          tables, labels, reaclib_lines)

    # 2. The same, with the three deuterium reactions of PArthENoPE 3.0 resampled onto those
    #    temperatures.
    worst, worst_above = 0.0, 0.0
    for i, (name, _, folder) in enumerate(REACTIONS):
        if name not in PIS2020_REACTIONS:
            continue
        path = args.primat / "primat" / "data" / "nuclear" / "tables" / folder / f"{folder}_parthenope3.0.txt"
        if PIS2020_REFERENCE not in open(path).readline():
            sys.exit(f"{name}: PRIMAT's table is not the PIS2020 rate of PArthENoPE 3.0")
        t9_fine, rate_fine = np.loadtxt(path, usecols=(0, 1)).T
        rate = np.exp(CubicSpline(np.log(t9_fine), np.log(rate_fine))(np.log(grid)))
        error = spline_error(grid, rate, t9_fine, rate_fine, 2.0)
        above = spline_error(grid, rate, t9_fine, rate_fine, 10.0)
        worst, worst_above = max(worst, error), max(worst_above, above)
        print(f"  {name:<12s} 60-point spline against PRIMAT's fine table: {error:.1e} up to T9 = 2, "
              f"{above:.1e} up to 10")
        if error > args.tolerance:
            sys.exit(f"{name}: the 60-point table does not reproduce the rate to {args.tolerance}")
        tables[i] = (name, PIS2020_SOURCE[0], grid, rate)
    labels = {tab[1]: labels[tab[1]] for tab in tables if tab[1] in labels} | dict(kept_labels)
    labels[PIS2020_SOURCE[0]] = PIS2020_SOURCE[1]
    write(args.output_dir / "rates_pis2020.dat",
          "PRIMAT's compilation with the three deuterium\n# reactions of PArthENoPE 3.0 (its default, "
          "PIS2020), as tables.",
          f"as bbn/rates_primat2024.dat, with d(p,g)he3, d(d,n)he3 and d(d,p)t from\n#         "
          f"primat/data/nuclear/tables/*/*_parthenope3.0.txt of {origin},\n#         evaluated there "
          f"from the source of PArthENoPE 3.0 and resampled here: the spline returns\n#         them "
          f"to {worst:.0e} over 0.01 <= T9 <= 2 and to {worst_above:.0e} up to 10 (PArthENoPE's fits "
          "end at\n#         T9 = 4 with a kink)",
          tables, labels, reaclib_lines)


if __name__ == "__main__":
    main()
