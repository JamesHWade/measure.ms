# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.3.5", "pynumpress==0.2.0"]
# ///
"""Write the small mass spectrometry files used by the package tests.

Every value is chosen by hand and written without ProteoWizard, so reading the
files back through mzR is an independent check. The numbers are synthetic.

    uv run tools/fixtures/make_fixtures.py
"""

import base64
import struct
import zlib
from pathlib import Path

import numpy as np
import pynumpress

MZML = "http://psi.hupo.org/ms/mzml"
NUMPRESS = {
    "linear": ("MS:1002312", "MS-Numpress linear prediction compression"),
    "slof": ("MS:1002314", "MS-Numpress short logged float compression"),
    "pic": ("MS:1002313", "MS-Numpress positive integer compression"),
}


def cv(accession, name, value="", unit=None):
    unit_text = ""
    if unit:
        ref = unit[0].split(":")[0]
        unit_text = (
            f' unitCvRef="{ref}" unitAccession="{unit[0]}" unitName="{unit[1]}"'
        )
    ref = accession.split(":")[0]
    return (
        f'<cvParam cvRef="{ref}" accession="{accession}" name="{name}" '
        f'value="{value}"{unit_text}/>'
    )


def binary(values, kind, unit, compression):
    values = np.asarray(values, dtype=np.float64)
    if compression == "linear" and len(values):
        scale = pynumpress.optimal_linear_fixed_point(values)
        data = bytes(pynumpress.encode_linear(values, scale))
    elif compression == "slof" and len(values):
        scale = pynumpress.optimal_slof_fixed_point(values)
        data = bytes(pynumpress.encode_slof(values, scale))
    elif compression == "pic" and len(values):
        data = bytes(pynumpress.encode_pic(values))
    else:
        data = zlib.compress(values.astype("<f8").tobytes())
        compression = None
    method = (
        cv(*NUMPRESS[compression])
        if compression
        else cv("MS:1000574", "zlib compression")
    )
    text = base64.b64encode(data).decode()
    return (
        f'<binaryDataArray encodedLength="{len(text)}">'
        f'{cv("MS:1000523", "64-bit float")}{method}{cv(*kind, unit=unit)}'
        f"<binary>{text}</binary></binaryDataArray>"
    )


MZ = (("MS:1000514", "m/z array"), ("MS:1000040", "m/z"))
COUNTS = (("MS:1000515", "intensity array"), ("MS:1000131", "number of detector counts"))
MINUTE = ("UO:0000031", "minute")
SECOND = ("UO:0000010", "second")


def precursor(p):
    isolation = (
        "<isolationWindow>"
        + cv("MS:1000827", "isolation window target m/z", p["target"], MZ[1])
        + cv("MS:1000828", "isolation window lower offset", p["lower"], MZ[1])
        + cv("MS:1000829", "isolation window upper offset", p["upper"], MZ[1])
        + "</isolationWindow>"
    )
    ion = cv("MS:1000744", "selected ion m/z", p["mz"], MZ[1])
    if p.get("charge"):
        ion += cv("MS:1000041", "charge state", p["charge"])
    if p.get("intensity"):
        ion += cv("MS:1000042", "peak intensity", p["intensity"], COUNTS[1])
    activation = cv("MS:1000422", "beam-type collision-induced dissociation")
    if p.get("energy"):
        activation += cv(
            "MS:1000045", "collision energy", p["energy"], ("UO:0000266", "electronvolt")
        )
    ref = f' spectrumRef="{p["parent"]}"' if p.get("parent") else ""
    return (
        f"<precursor{ref}>{isolation}<selectedIonList count=\"1\"><selectedIon>"
        f"{ion}</selectedIon></selectedIonList><activation>{activation}"
        "</activation></precursor>"
    )


def spectrum(index, s, time_unit, compression):
    params = []
    if s.get("level"):
        params.append(cv("MS:1000511", "ms level", s["level"]))
    if s.get("polarity"):
        accession = {"positive": "MS:1000130", "negative": "MS:1000129"}[s["polarity"]]
        params.append(cv(accession, f'{s["polarity"]} scan'))
    if s.get("type"):
        accession = {"centroid": "MS:1000127", "profile": "MS:1000128"}[s["type"]]
        params.append(cv(accession, f'{s["type"]} spectrum'))
    start = (
        cv("MS:1000016", "scan start time", s["time"], time_unit)
        if s.get("time") is not None
        else ""
    )
    precursors = s.get("precursors", [])
    plist = (
        f'<precursorList count="{len(precursors)}">'
        + "".join(precursor(p) for p in precursors)
        + "</precursorList>"
        if precursors
        else ""
    )
    return (
        f'<spectrum index="{index}" id="{s["id"]}" '
        f'defaultArrayLength="{len(s["mz"])}">{"".join(params)}'
        f'<scanList count="1">{cv("MS:1000795", "no combination")}'
        f"<scan>{start}</scan></scanList>{plist}"
        f'<binaryDataArrayList count="2">'
        f"{binary(s['mz'], *MZ, compression[0])}"
        f"{binary(s['intensity'], *COUNTS, compression[1])}"
        "</binaryDataArrayList></spectrum>"
    )


def chromatogram(index, c, time_unit):
    body = ""
    if c.get("q1"):
        body = (
            cv("MS:1001473", "selected reaction monitoring chromatogram")
            + cv("MS:1000130", "positive scan")
            + "<precursor><isolationWindow>"
            + cv("MS:1000827", "isolation window target m/z", c["q1"], MZ[1])
            + "</isolationWindow><activation>"
            + cv("MS:1000133", "collision-induced dissociation")
            + cv("MS:1000045", "collision energy", c["energy"], ("UO:0000266", "electronvolt"))
            + "</activation></precursor><product><isolationWindow>"
            + cv("MS:1000827", "isolation window target m/z", c["q3"], MZ[1])
            + "</isolationWindow></product>"
        )
    else:
        body = cv("MS:1000235", "total ion current chromatogram")
    time = (("MS:1000595", "time array"), time_unit)
    return (
        f'<chromatogram index="{index}" id="{c["id"]}" '
        f'defaultArrayLength="{len(c["time"])}">{body}'
        f'<binaryDataArrayList count="2">{binary(c["time"], *time, None)}'
        f"{binary(c['intensity'], *COUNTS, None)}"
        "</binaryDataArrayList></chromatogram>"
    )


def mzml(spectra, chromatograms, time_unit=MINUTE, compression=(None, None)):
    slist = (
        f'<spectrumList count="{len(spectra)}" defaultDataProcessingRef="dp">'
        + "\n".join(
            spectrum(i, s, time_unit, compression) for i, s in enumerate(spectra)
        )
        + "</spectrumList>"
        if spectra
        else ""
    )
    clist = (
        f'<chromatogramList count="{len(chromatograms)}" defaultDataProcessingRef="dp">'
        + "\n".join(
            chromatogram(i, c, time_unit) for i, c in enumerate(chromatograms)
        )
        + "</chromatogramList>"
        if chromatograms
        else ""
    )
    return f"""<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="{MZML}" version="1.1.0">
<cvList count="2"><cv id="MS" fullName="PSI-MS" version="4.1.0" URI="https://purl.obolibrary.org/obo/ms.obo"/><cv id="UO" fullName="Unit Ontology" version="1" URI="https://purl.obolibrary.org/obo/uo.obo"/></cvList>
<fileDescription><fileContent>{cv("MS:1000294", "mass spectrum")}</fileContent></fileDescription>
<softwareList count="1"><software id="gen" version="1">{cv("MS:1000799", "custom unreleased software tool", "make_fixtures.py")}</software></softwareList>
<instrumentConfigurationList count="1"><instrumentConfiguration id="IC1">{cv("MS:1000703", "micrOTOF-Q")}<componentList count="3"><source order="1">{cv("MS:1000073", "electrospray ionization")}</source><analyzer order="2">{cv("MS:1000084", "time-of-flight")}</analyzer><detector order="3">{cv("MS:1000253", "electron multiplier")}</detector></componentList></instrumentConfiguration></instrumentConfigurationList>
<dataProcessingList count="1"><dataProcessing id="dp"><processingMethod order="1" softwareRef="gen">{cv("MS:1000544", "Conversion to mzML")}</processingMethod></dataProcessing></dataProcessingList>
<run id="run" defaultInstrumentConfigurationRef="IC1">
{slist}{clist}
</run>
</mzML>
"""


PARENT = dict(
    parent="scan=1", target=250.5, lower=0.5, upper=0.7, mz=250.5,
    charge=1, intensity=300, energy=25,
)
SPECTRA = [
    dict(id="scan=1", level=1, polarity="positive", type="centroid", time=0.5,
         mz=[100.0, 100.01, 250.5], intensity=[10, 20, 300]),
    dict(id="scan=2", level=1, polarity="positive", type="centroid", time=0.51,
         mz=[], intensity=[]),
    dict(id="scan=3", level=2, polarity="positive", type="centroid", time=0.52,
         mz=[80.05, 120.25], intensity=[40, 160], precursors=[PARENT]),
    dict(id="scan=5", level=1, polarity="negative", type="centroid", time=0.53,
         mz=[99.5, 199.25], intensity=[7, 70]),
    dict(id="scan=6", level=1, polarity="positive", type="profile", time=0.54,
         mz=[250.4, 250.5, 250.6], intensity=[50, 100, 50]),
    dict(id="scan=7", level=1, time=0.55, mz=[150.0], intensity=[15]),
    dict(id="scan=8", level=2, polarity="positive", type="centroid", time=0.56,
         mz=[60.5], intensity=[5],
         precursors=[PARENT, dict(target=100, lower=0.5, upper=0.5, mz=100.01)]),
    dict(id="scan=9", level=1, polarity="positive", type="centroid", time=0.6,
         mz=[100.0, 250.5], intensity=[12, 600]),
]
TRANSITIONS = [
    dict(id="TIC", time=[0.1, 0.2, 0.3], intensity=[11, 220, 33]),
    dict(id="SRM caffeine 195.1 to 138.1", q1=195.1, q3=138.1, energy=20,
         time=[0.1, 0.2, 0.3], intensity=[10, 200, 30]),
    dict(id="SRM caffeine 195.1 to 110.1", q1=195.1, q3=110.1, energy=25,
         time=[0.15, 0.25], intensity=[1, 20]),
]


def mzxml(spectra):
    """Scans as interleaved, big-endian 32-bit m/z and intensity pairs."""
    scans = []
    for s in spectra:
        pairs = [v for pair in zip(s["mz"], s["intensity"]) for v in pair]
        data = base64.b64encode(struct.pack(f">{len(pairs)}f", *pairs)).decode()
        number = s["id"].removeprefix("scan=")
        attributes = [
            f'num="{number}"', f'msLevel="{s["level"]}"',
            f'peaksCount="{len(s["mz"])}"',
            f'retentionTime="PT{s["time"] * 60:g}S"',
        ]
        if s.get("polarity"):
            attributes.append(f'polarity="{"+" if s["polarity"] == "positive" else "-"}"')
        if s.get("type"):
            attributes.append(f'centroided="{int(s["type"] == "centroid")}"')
        parent = "".join(
            f'<precursorMz precursorIntensity="{p["intensity"]}" '
            f'precursorScanNum="1" precursorCharge="{p["charge"]}" '
            f'activationMethod="HCD">{p["mz"]}</precursorMz>'
            for p in s.get("precursors", [])[:1]
        )
        if parent:
            attributes.append(f'collisionEnergy="{PARENT["energy"]}"')
        scans.append(
            f'<scan {" ".join(attributes)}>{parent}<peaks precision="32" '
            f'byteOrder="network" contentType="m/z-int" compressionType="none" '
            f'compressedLen="0">{data}</peaks></scan>'
        )
    body = "\n".join(scans)
    return f"""<?xml version="1.0" encoding="ISO-8859-1"?>
<mzXML xmlns="http://sashimi.sourceforge.net/schema_revision/mzXML_3.2">
<msRun scanCount="{len(spectra)}" startTime="PT30S" endTime="PT36S">
<parentFile fileName="synthetic.raw" fileType="RAWData" fileSha1="{'0' * 40}"/>
<msInstrument><msManufacturer category="msManufacturer" value="Synthetic"/><msModel category="msModel" value="Synthetic"/><msIonisation category="msIonisation" value="electrospray ionization"/><msMassAnalyzer category="msMassAnalyzer" value="time-of-flight"/><msDetector category="msDetector" value="electron multiplier"/><software type="acquisition" name="make_fixtures.py" version="1"/></msInstrument>
<dataProcessing><software type="conversion" name="make_fixtures.py" version="1"/></dataProcessing>
{body}
</msRun>
</mzXML>
"""


def main(package):
    examples = package / "inst" / "extdata"
    fixtures = package / "tests" / "testthat" / "fixtures"
    in_seconds = [{**s, "time": round(s["time"] * 60, 6)} for s in SPECTRA]
    untimed = [{**s, "time": None if s["id"] == "scan=9" else s["time"]} for s in SPECTRA]
    files = {
        examples / "numpress.mzML": mzml(SPECTRA, [], compression=("linear", "slof")),
        examples / "scans.mzXML": mzxml(SPECTRA[:6] + SPECTRA[7:]),
        examples / "srm.mzML": mzml([], TRANSITIONS),
        fixtures / "zlib.mzML": mzml(in_seconds, TRANSITIONS, time_unit=SECOND),
        fixtures / "untimed.mzML": mzml(untimed, []),
        fixtures / "srm-seconds.mzML": mzml(
            [],
            [{**c, "time": [round(t * 60, 6) for t in c["time"]]} for c in TRANSITIONS],
            time_unit=SECOND,
        ),
    }
    for path, text in files.items():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main(Path(__file__).resolve().parents[2])
