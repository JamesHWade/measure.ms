# /// script
# requires-python = ">=3.12"
# dependencies = ["lxml==6.0.2", "numpy==2.3.5", "psims==1.4.0", "pynumpress==0.2.0", "pyteomics==5.0.2"]
# ///
"""Summarize mzML and mzXML files with Pyteomics, without mzR or ProteoWizard.

    uv run tools/qualification/oracle.py OUTPUT_DIR FILE [FILE ...]

Writes one table of scans, one of precursors and one of chromatograms per file.
Array columns hold the SHA-256 of the values as little-endian doubles.
"""

import csv
import hashlib
import sys
from pathlib import Path

import numpy as np
from lxml import etree
from pyteomics import mzml, mzxml


def digest(values):
    return hashlib.sha256(np.asarray(values, dtype="<f8").tobytes()).hexdigest()


def blank(value):
    return "" if value is None else value


def number(value):
    return "" if value is None else repr(float(value))


def seconds(value):
    if value is None:
        return ""
    unit = getattr(value, "unit_info", None)
    factor = {"minute": 60.0, "second": 1.0}[unit]
    return repr(float(value) * factor)


def write(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)


SCANS = ["scan_index", "id", "ms_level", "polarity", "spectrum_type",
         "retention_time", "point_count", "mz_sha256", "intensity_sha256"]
PRECURSORS = ["scan_index", "precursor_index", "selected_ion_mz",
              "selected_ion_charge", "selected_ion_intensity", "collision_energy"]
CHROMATOGRAMS = ["index", "id", "time_unit", "point_count", "time_sha256",
                 "intensity_sha256", "q1", "q3"]


def spectra_mzml(path):
    scans, precursors = [], []
    with mzml.MzML(str(path), use_index=False) as reader:
        for index, s in enumerate(reader, start=1):
            polarity = (
                "positive" if "positive scan" in s
                else "negative" if "negative scan" in s else None
            )
            kind = (
                "centroid" if "centroid spectrum" in s
                else "profile" if "profile spectrum" in s else None
            )
            start = s["scanList"]["scan"][0].get("scan start time")
            mz = s.get("m/z array", [])
            intensity = s.get("intensity array", [])
            scans.append([
                index, s["id"], blank(s.get("ms level")), blank(polarity),
                blank(kind), seconds(start), len(mz), digest(mz), digest(intensity),
            ])
            for order, p in enumerate(
                s.get("precursorList", {}).get("precursor", []), start=1
            ):
                ion = (p.get("selectedIonList") or {}).get("selectedIon", [{}])[0]
                precursors.append([
                    index, order, number(ion.get("selected ion m/z")),
                    blank(ion.get("charge state")), number(ion.get("peak intensity")),
                    number((p.get("activation") or {}).get("collision energy")),
                ])
    return scans, precursors


def time_units(path):
    """Pyteomics drops the unit of a chromatogram's time array."""
    units = []
    for _, node in etree.iterparse(
        str(path), tag="{*}chromatogram", resolve_entities=False, no_network=True,
        huge_tree=True,
    ):
        found = node.findall(".//{*}cvParam[@accession='MS:1000595']")
        units.append(found[0].get("unitName") if found else None)
        node.clear()
    return units


def chromatograms_mzml(path):
    rows = []
    units = time_units(path)
    with mzml.MzML(str(path), use_index=False) as reader:
        for index, c in enumerate(
            reader.iterfind("chromatogram", read_schema=False), start=1
        ):
            def target(name):
                window = (c.get(name) or [{}])[0].get("isolationWindow") or {}
                return number(window.get("isolation window target m/z"))

            time = c.get("time array", [])
            rows.append([
                index, c["id"], blank(units[index - 1]), len(time),
                digest(time), digest(c.get("intensity array", [])),
                target("precursor"), target("product"),
            ])
    return rows


def flatten(scan):
    yield scan
    for child in scan.get("scan", []):
        yield from flatten(child)


def yes(flag):
    return str(flag).lower() in ("1", "true")


def spectra_mzxml(path):
    scans, precursors = [], []
    index = 0
    # A file can say once that all its scans are centroided.
    with mzxml.MzXML(str(path), use_index=False) as reader:
        steps = list(reader.iterfind("dataProcessing"))
    default = "centroid" if any(yes(s.get("centroided")) for s in steps) else ""
    with mzxml.MzXML(str(path), use_index=False) as reader:
        for scan in reader:
            for s in flatten(scan):
                index += 1
                mz = s.get("m/z array", [])
                flag = s.get("centroided")
                time = s.get("retentionTime")
                scans.append([
                    index, s["num"], s["msLevel"],
                    {"+": "positive", "-": "negative"}.get(s.get("polarity"), ""),
                    default if flag is None else "centroid" if yes(flag) else "profile",
                    "" if time is None else seconds(time),
                    len(mz), digest(mz), digest(s.get("intensity array", [])),
                ])
                for order, p in enumerate(s.get("precursorMz", []), start=1):
                    precursors.append([
                        index, order, number(p.get("precursorMz")),
                        blank(p.get("precursorCharge")),
                        number(p.get("precursorIntensity")),
                        number(s.get("collisionEnergy")),
                    ])
    return scans, precursors


def main(out, paths):
    out.mkdir(parents=True, exist_ok=True)
    for path in paths:
        if path.suffix.lower() == ".mzxml":
            scans, precursors = spectra_mzxml(path)
            chromatograms = []
        else:
            scans, precursors = spectra_mzml(path)
            chromatograms = chromatograms_mzml(path)
        write(out / f"{path.name}.scans.csv", SCANS, scans)
        write(out / f"{path.name}.precursors.csv", PRECURSORS, precursors)
        write(out / f"{path.name}.chromatograms.csv", CHROMATOGRAMS, chromatograms)
        print(f"{path.name}: {len(scans)} scans, {len(chromatograms)} chromatograms")


if __name__ == "__main__":
    main(Path(sys.argv[1]), [Path(p) for p in sys.argv[2:]])
