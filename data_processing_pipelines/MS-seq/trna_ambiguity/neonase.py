"""Centroiding and acquisition settings for the pinned RNOme NeoNASE search.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
from collections import Counter
import os
import re
from pathlib import Path
from xml.parsers import expat

PREFIX = Path("/opt/neonase")
PROFILE_DIR = Path(__file__).resolve().parents[1] / "NASE_tRNA"
PROFILE = PROFILE_DIR / "NASE.ini"
ACQUISITIONS = {"001": PROFILE_DIR / "HRP_C_001_3.ini",
                "008": PROFILE_DIR / "HRP_C_008_4.ini",
                "015": PROFILE_DIR / "HRP_C_015_2.ini"}


def environment():
    # Scope the alternate libraries and modification catalog to these tools.
    return dict(os.environ, LD_LIBRARY_PATH=str(PREFIX / "lib"),
                OPENMS_DATA_PATH=str(PREFIX / "share/OpenMS"), OPENMS_DISABLE_UPDATE_CHECK="ON")


def ms2_types(path):
    """Count spectrum-level MS2 type annotations without decoding binary arrays."""
    parser = expat.ParserCreate(namespace_separator="|")
    groups, stack, counts = {}, [], Counter()
    spectrum = None
    group = None

    def start(name, attrs):
        nonlocal spectrum, group
        tag = name.rsplit("|", 1)[-1]
        parent = stack[-1] if stack else None
        stack.append(tag)
        if tag == "spectrum":
            spectrum = {}
        elif tag == "referenceableParamGroup":
            group = groups[attrs["id"]] = {}
        elif tag in ("cvParam", "referenceableParamGroupRef") and parent in ("spectrum", "referenceableParamGroup"):
            params = spectrum if parent == "spectrum" else group
            if tag == "referenceableParamGroupRef":
                params.update(groups[attrs["ref"]])
            elif attrs.get("accession") in ("MS:1000511", "MS:1000127", "MS:1000128"):
                params[attrs["accession"]] = attrs.get("value", "")

    def end(name):
        nonlocal spectrum, group
        tag = stack.pop()
        if tag == "spectrum":
            if "MS:1000511" not in spectrum:
                raise ValueError("Spectrum missing MS level in mzML")
            if spectrum["MS:1000511"] == "2":
                centroid, profile = "MS:1000127" in spectrum, "MS:1000128" in spectrum
                if centroid and profile:
                    raise ValueError("An MS2 spectrum declares both centroid and profile mode")
                counts["centroid" if centroid else "profile" if profile else "unknown"] += 1
            spectrum = None
        elif tag == "referenceableParamGroup":
            group = None

    parser.StartElementHandler, parser.EndElementHandler = start, end
    with path.open("rb") as stream:
        try:
            parser.ParseFile(stream)
        except (expat.ExpatError, KeyError) as exc:
            raise ValueError(f"Invalid mzML metadata in {path}: {exc}") from exc
    if not counts:
        raise ValueError("No MS2 spectra in input mzML")
    return dict(counts)


def preparation(counts, explicit):
    known = set(counts) - {"unknown"}
    if len(known) > 1:
        raise ValueError("Mixed profile and centroid MS2. Supply mzML with uniformly centroided MS2.")
    if explicit != "auto":
        if known and explicit not in known:
            raise ValueError(f"--ms2-type {explicit} conflicts with the mzML MS2 annotations.")
        return explicit
    if "unknown" in counts:
        raise ValueError("Missing MS2 type annotations. Specify --ms2-type profile or centroid after checking the data.")
    return next(iter(known))


def scoring_summary(log):
    """Report the engine's recorded decision, including rejected Percolator fits."""
    for line in log.read_text().splitlines():
        fit = re.search(r"Rescored the best hits of (\d+) spectra \((\d+) decoys\) with Percolator", line)
        if fit:
            return {"method": "percolator", "spectrum_winners": int(fit[1]), "decoys": int(fit[2])}
        if "Using the native search score" in line:
            return {"method": "native", "reason": line.removeprefix("Warning: ").strip()}
    return {"method": "no_rescoring_reported"}
