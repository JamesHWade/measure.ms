# /// script
# requires-python = ">=3.12,<3.14"
# dependencies = ["PyMassSpec==2.5.0"]
# ///
"""Find compounds in a GC-MS run with PyMassSpec. Run by gc_compare.R.

    uv run tools/qualification/gc_oracle.py RUN.cdf PEAKS.csv CUTOFF

The Biller-Biemann method looks for moments when several ions reach a maximum
together. A peak is kept if at least three ions reach CUTOFF.
"""

import csv
import sys

from pyms.BillerBiemann import BillerBiemann, num_ions_threshold, rel_threshold
from pyms.GCMS.IO.ANDI import ANDI_reader
from pyms.IntensityMatrix import build_intensity_matrix_i


def main(source, output, cutoff):
    matrix = build_intensity_matrix_i(ANDI_reader(source))
    peaks = BillerBiemann(matrix, points=9, scans=2)
    peaks = num_ions_threshold(rel_threshold(peaks, percent=2), n=3, cutoff=cutoff)
    with open(output, "w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["location", "mz", "height"])
        for peak in peaks:
            spectrum = peak.mass_spectrum
            for mz, height in zip(spectrum.mass_list, spectrum.mass_spec):
                if height >= cutoff:
                    writer.writerow([peak.rt, mz, height])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]))
