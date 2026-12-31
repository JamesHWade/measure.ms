# /// script
# requires-python = ">=3.12"
# dependencies = ["isospecpy==2.6.3", "molmass==2026.11.1", "numpy==2.3.5", "pyteomics==5.0.2"]
# ///
"""Calculate ion masses and isotope patterns without enviPat.

    uv run tools/qualification/ions_oracle.py OUTPUT.csv

Pyteomics gives the monoisotopic mass and the table of natural isotopes. IsoSpec
calculates the isotope pattern from that table. IsoSpec's own table has more
carbon-13 (1.0788% against 1.07%), which shifts the pattern of a large ion.

The atoms in each adduct are written out here, so the R adduct parser is checked
too.
"""

import csv
import re
import sys

import IsoSpecPy
import numpy as np
from molmass import ELECTRON
from pyteomics import mass

COMPOUNDS = {
    "caffeine": "C8H10N4O2",
    "paracetamol": "C8H9NO2",
    "reserpine": "C33H40N2O9",
    "triolein": "C57H104O6",
    "dichlorobenzene": "C6H4Cl2",
    "chlordecone": "C10Cl10O",
    "decabromodiphenyl ether": "C12Br10O",
    "PFOS": "C8HF17O3S",
    "phenylboronic acid": "C6H7BO2",
    "ferrocene": "C10H10Fe",
    "selenomethionine": "C5H11NO2Se",
    "cisplatin": "Cl2H6N2Pt",
    "tributyltin chloride": "C12H27ClSn",
    "cyanocobalamin": "C63H88CoN14O14P",
    "insulin": "C257H383N65O77S6",
    "toluene-d8": "C7D8",
    "glucose-13C6": "[13C]6H12O6",
}

# Molecules, atoms gained or lost, charge.
ADDUCTS = {
    "[M]+": (1, {}, 1),
    "[M+H]+": (1, {"H": 1}, 1),
    "[M+NH4]+": (1, {"N": 1, "H": 4}, 1),
    "[2M+Na]+": (2, {"Na": 1}, 1),
    "[M+C2H3N+H]+": (1, {"C": 2, "H": 4, "N": 1}, 1),
    "[M+2H]2+": (1, {"H": 2}, 2),
    "[M+3K]3+": (1, {"K": 3}, 3),
    "[M+Cl]-": (1, {"Cl": 1}, -1),
    "[M+CHO2]-": (1, {"C": 1, "H": 1, "O": 2}, -1),
}

LABELS = {"D": ("H", 2), "[13C]": ("C", 13)}


def atoms(formula):
    pairs = re.findall(r"(\[13C\]|[A-Z][a-z]?)(\d*)", formula)
    return {element: int(count or 1) for element, count in pairs}


def isotope_pattern(counts):
    isotopes = [
        [value for number, value in sorted(mass.nist_mass[element].items()) if number and value[1] > 0]
        for element in counts
    ]
    pattern = IsoSpecPy.IsoTotalProb(
        0.9999999,
        atomCounts=list(counts.values()),
        isotopeMasses=[[m for m, _ in x] for x in isotopes],
        isotopeProbabilities=[[p for _, p in x] for x in isotopes],
    )
    return pattern.np_masses(), pattern.np_probs()


def main(output):
    with open(output, "w", newline="") as handle:
        rows = csv.writer(handle)
        rows.writerow(["candidate_id", "formula", "adduct", "monoisotopic", "peaks", "shift", "mz", "abundance"])
        for name, formula in COMPOUNDS.items():
            for adduct, (molecules, change, charge) in ADDUCTS.items():
                counts = {k: molecules * n for k, n in atoms(formula).items()}
                for element, n in change.items():
                    counts[element] = counts.get(element, 0) + n
                fixed = sum(
                    n * mass.nist_mass[LABELS[k][0]][LABELS[k][1]][0]
                    for k, n in counts.items()
                    if k in LABELS
                )
                natural = {k: n for k, n in counts.items() if k not in LABELS}
                fixed -= charge * ELECTRON.mass
                # Entry 0 is the most common isotope.
                main_mass = sum(n * mass.nist_mass[k][0][0] for k, n in natural.items())
                if natural:
                    masses, probs = isotope_pattern(natural)
                else:
                    masses, probs = np.zeros(1), np.ones(1)
                shift = np.rint((masses - main_mass) / 1.0025).astype(int)
                ion = [name, formula, adduct, repr((main_mass + fixed) / abs(charge))]

                def write(kind, s, peak_mass, size):
                    peak_mz = (float(peak_mass) + fixed) / abs(charge)
                    rows.writerow([*ion, kind, s, repr(peak_mz), repr(float(size))])

                sizes = {s: probs[shift == s].sum() for s in np.unique(shift)}
                largest = max(sizes.values())
                for s, size in sizes.items():
                    if size / largest >= 1e-3:
                        mean = np.average(masses[shift == s], weights=probs[shift == s])
                        write("combined", s, mean, size / largest)
                for i in np.flatnonzero(probs >= 0.01 * probs.max()):
                    write("resolved", shift[i], masses[i], probs[i] / probs.max())


if __name__ == "__main__":
    main(sys.argv[1])
