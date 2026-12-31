# /// script
# requires-python = ">=3.12,<3.15"
# dependencies = ["numpy==2.3.5", "pyopenms==3.5.0"]
# ///
"""Pick peaks in profile spectra with OpenMS. Run by centroid_compare.R.

    uv run tools/qualification/centroid_oracle.py RUN.mzML PEAKS.csv MIN_INTENSITY

PeakPickerHiRes fits a spline through each peak, so it shares neither code nor
method with measure_ms_centroid().
"""

import sys

import numpy as np
import pyopenms as oms


def main(source, output, min_intensity):
    run, picked = oms.MSExperiment(), oms.MSExperiment()
    oms.MzMLFile().load(source, run)
    picker = oms.PeakPickerHiRes()
    settings = picker.getParameters()
    settings.setValue("signal_to_noise", 0.0)
    picker.setParameters(settings)
    picker.pickExperiment(run, picked, True)
    rows = []
    for index, spectrum in enumerate(picked):
        mz, intensity = spectrum.get_peaks()
        keep = intensity >= min_intensity
        rows.append(np.column_stack([np.full(keep.sum(), index + 1), mz[keep], intensity[keep]]))
    np.savetxt(output, np.vstack(rows), delimiter=",", header="scan,mz,intensity", comments="", fmt=["%d", "%.9f", "%.4f"])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]))
