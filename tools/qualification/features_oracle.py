# /// script
# requires-python = ">=3.12,<3.15"
# dependencies = ["numpy==2.3.5", "pyopenms==3.5.0"]
# ///
"""Find chromatographic peaks with OpenMS. Run by features_compare.R.

    uv run tools/qualification/features_oracle.py POINTS.csv PEAKS.csv PPM MIN_WIDTH MIN_HEIGHT

POINTS.csv has the columns time, mz and intensity. MassTraceDetection links
centroids from scan to scan, starting from the tallest, and ElutionPeakDetection
splits each trace where the smoothed signal dips. Neither uses wavelets.
"""

import sys

import numpy as np
import pyopenms as oms


def main(source, output, ppm, min_width, min_height):
    time, mz, intensity = np.loadtxt(source, delimiter=",", skiprows=1, unpack=True)
    run = oms.MSExperiment()
    for value in np.unique(time):
        here = time == value
        spectrum = oms.MSSpectrum()
        spectrum.setMSLevel(1)
        spectrum.setRT(float(value))
        spectrum.set_peaks((mz[here], intensity[here]))
        run.addSpectrum(spectrum)
    run.sortSpectra(True)

    traces = []
    finder = oms.MassTraceDetection()
    settings = finder.getDefaults()
    settings.setValue("mass_error_ppm", ppm)
    settings.setValue("noise_threshold_int", min_height / 10)
    settings.setValue("chrom_peak_snr", 3.0)
    settings.setValue("min_trace_length", min_width)
    finder.setParameters(settings)
    finder.run(run, traces, 0)

    peaks = []
    splitter = oms.ElutionPeakDetection()
    settings = splitter.getDefaults()
    settings.setValue("chrom_fwhm", min_width)
    settings.setValue("width_filtering", "off")
    splitter.setParameters(settings)
    splitter.detectPeaks(traces, peaks)

    rows = []
    for peak in peaks:
        # pyOpenMS gives the outline of a trace but not its points.
        (start, low), (end, high) = peak.getConvexhull().getBoundingBox2D()
        here = (time >= start) & (time <= end) & (mz >= low) & (mz <= high)
        top = intensity[here].argmax()
        rows.append((peak.getCentroidMZ(), time[here][top], start, end, intensity[here][top]))
    np.savetxt(output, np.array(rows), delimiter=",", header="mz,location,start,end,height", comments="", fmt="%.6f")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], *map(float, sys.argv[3:]))
