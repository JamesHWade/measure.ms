# /// script
# requires-python = ">=3.12"
# dependencies = ["matchms==1.0.0", "numpy==2.3.5"]
# ///
"""Score every pair of spectra with matchms. Run by spectra_compare.R.

    uv run tools/qualification/spectra_oracle.py SPECTRA.json SCORES.csv TOLERANCE

The neutral-loss score in matchms pairs peaks greedily, which is not always the
highest total. Its exact cosine score gives the same definition when m/z is
replaced by the distance from the precursor, so this script does that.
"""

import csv
import json
import logging
import sys

import numpy as np
from matchms import Spectrum
from matchms.similarity import CosineHungarian, ModifiedCosineHungarian


def spectrum(entry, mz):
    return Spectrum(
        mz=mz,
        intensities=np.array(entry["intensity"], dtype=float),
        metadata={"precursor_mz": entry["precursor_mz"]},
    )


def main(source, output, tolerance):
    logging.getLogger("matchms").setLevel("ERROR")
    with open(source) as handle:
        entries = json.load(handle)
    mz = [np.array(entry["mz"], dtype=float) for entry in entries]
    plain = [spectrum(e, m) for e, m in zip(entries, mz)]
    # The offset keeps every value positive, as matchms requires.
    losses = [spectrum(e, m - e["precursor_mz"] + 5000) for e, m in zip(entries, mz)]
    options = {
        "tolerance": tolerance,
        "mz_power": 0,
        "intensity_power": 0.5,
        "noise_cutoff": 0,
        "remove_precursor": False,
    }
    exact, modified = CosineHungarian(**options), ModifiedCosineHungarian(**options)
    scores = {
        "cosine": (exact, plain),
        "modified_cosine": (modified, plain),
        "neutral_loss": (exact, losses),
    }
    with open(output, "w", newline="") as handle:
        rows = csv.writer(handle)
        rows.writerow(["type", "scan", "reference", "score", "matched_peaks"])
        for name, (engine, spectra) in scores.items():
            for i, a in enumerate(spectra):
                for j, b in enumerate(spectra):
                    pair = engine.pair(a, b)
                    rows.writerow([name, i + 1, j + 1, repr(float(pair["score"])), int(pair["matches"])])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]))
