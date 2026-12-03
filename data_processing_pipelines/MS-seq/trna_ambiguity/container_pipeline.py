#!/usr/bin/env python3
"""Run the pinned NASE search and project the resulting tRNA matches.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import time
import xml.etree.ElementTree as ET

from merged_sites import load_coordinates
from phase_exports import REFERENCE, project, reference_arguments, sha, valid_sample
from trna_groups import load_reference, validate_cutoff


PACKAGE = Path(__file__).resolve().parent
PROFILES = PACKAGE.parent / "NASE_tRNA"
INPUT_FILES = {
    "reference_fasta": "reference.fasta",
    "member_to_group": "member_to_group.json",
    "group_to_members": "group_to_members.json",
    "nase_ini": "NASE.ini",
    "decoy_ini": "decoy_database.ini",
    "chebi_mapping": "chebi_mapping.csv",
    "merged_reference": "merged_reference.fasta",
    "position_dict": "position_dict.json",
    "bed_labels_source": "renaming_functions.py",
    "phase2_ms_bed": "phase2_MS_input.bed",
}


def nonnegative_float(value):
    value = float(value)
    if not math.isfinite(value) or value < 0:
        raise argparse.ArgumentTypeError("Value must be finite and >= 0")
    return value


def thread_count(value):
    value = int(value)
    if value < 0:
        raise argparse.ArgumentTypeError("Thread count must be >= 0 (0 means all available cores)")
    return value


def parser():
    result = argparse.ArgumentParser(description=__doc__)
    result.add_argument("mzml", type=Path)
    result.add_argument("--output-dir", type=Path, required=True)
    result.add_argument("--sample-id", help="Sample label (default: input filename without .mzML)")
    reference_arguments(result)
    result.add_argument("--min-coverage", type=validate_cutoff,
                        help="Backbone fragment coverage (0 disables; omitted uses the INI)")
    result.add_argument("--nase-ini", type=Path, default=PROFILES / "NASE.ini")
    result.add_argument("--decoy-ini", type=Path, default=PROFILES / "decoy_database.ini")
    result.add_argument("--chebi-mapping", type=Path, default=PROFILES / "ChEBI_ID_RNA_mods_compatible.csv")
    result.add_argument("--precursor-tolerance", type=nonnegative_float, metavar="PPM")
    result.add_argument("--product-tolerance", type=nonnegative_float, metavar="PPM")
    result.add_argument("--threads", type=thread_count, help="Override threads; omitted uses the INI")
    result.add_argument("--q-cutoff", type=validate_cutoff, default=0.05,
                        help="PSM q cutoff for the projected report (default: 0.05)")
    result.add_argument("--resume", action="store_true", help="Resume this exact input/settings combination")
    return result


def save(path, value):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, indent=2) + "\n")
    tmp.replace(path)


def run(command, log):
    print("Running", Path(command[0]).name, flush=True)
    start = time.monotonic()
    with log.open("w") as output:
        completed = subprocess.run(command, stdout=output, stderr=subprocess.STDOUT)
    record = {"command": command, "exit_code": completed.returncode,
              "elapsed_seconds": time.monotonic() - start}
    save(log.with_suffix(".command.json"), record)
    if completed.returncode:
        raise RuntimeError(f"{command[0]} failed ({completed.returncode}); see {log}")
    return record


def overrides(args):
    command = []
    # Set the units together with each explicit tolerance override.
    if args.precursor_tolerance is not None:
        command += ["-precursor:mass_tolerance", str(args.precursor_tolerance),
                    "-precursor:mass_tolerance_unit", "ppm"]
    if args.product_tolerance is not None:
        command += ["-fragment:mass_tolerance", str(args.product_tolerance),
                    "-fragment:mass_tolerance_unit", "ppm"]
    if args.threads is not None:
        command += ["-threads", str(args.threads)]
    if args.min_coverage is not None:
        command += ["-report:require_coverage", str(args.min_coverage)]
    return command


def validate_search_profile(path):
    """Check that the profile retains top-score ties and estimates q-values."""
    root = ET.parse(path).getroot()
    fdr = root.find("./NODE[@name='NucleicAcidSearchEngine']/NODE[@name='1']/NODE[@name='fdr']")
    if fdr is None:
        return  # NASE defaults enable FDR, with a cutoff of 1.
    parameters = {item.attrib["name"]: item.attrib["value"] for item in fdr.findall("ITEM")}
    if float(parameters.get("cutoff", "1")) != 1:
        raise ValueError("trna-merged requires fdr:cutoff=1 to retain top-score ties. "
                         "Use --q-cutoff to filter the projected report.")
    if not parameters.get("decoy_pattern", "DECOY_"):
        raise ValueError("trna-merged requires NASE target-decoy q-values. Set fdr:decoy_pattern in the profile.")


def search(args):
    if args.group_to_members is None and args.member_to_group.resolve() == REFERENCE / "member_to_group.json":
        args.group_to_members = REFERENCE / "group_to_members.json"
    source_paths = {name: getattr(args, name).resolve() for name in ("mzml", *INPUT_FILES)
                    if getattr(args, name) is not None}
    for name, path in source_paths.items():
        if not path.is_file():
            raise ValueError(f"Missing {name}: {path}")
    sequences, mapping, _, _ = load_reference(
        source_paths["reference_fasta"], source_paths["member_to_group"],
        source_paths.get("group_to_members"), allow_unassigned=True)
    load_coordinates(source_paths["merged_reference"], source_paths["position_dict"], sequences, mapping,
                     verify_terminal_cca=True)
    validate_search_profile(source_paths["nase_ini"])
    sample_id = args.sample_id if args.sample_id is not None else args.mzml.stem
    if not valid_sample(sample_id):
        raise ValueError("Sample ID must be a nonempty filename stem and cannot be tRNA_with_multimap")
    nase = shutil.which("NucleicAcidSearchEngine")
    decoy = shutil.which(os.environ.get("DECOY_DATABASE_EXECUTABLE", "DecoyDatabase"))
    if not nase or not decoy:
        raise RuntimeError("NASE or DecoyDatabase executable is unavailable")

    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    provenance = {
        "sample_id": sample_id,
        "inputs": {name: {"path": str(path), "sha256": sha(path)} for name, path in source_paths.items()},
        "q_cutoff": args.q_cutoff,
        "search_overrides": overrides(args),
        "executables": {path: sha(Path(path)) for path in (nase, decoy)},
        "code_sha256": {name: sha(PACKAGE / name) for name in (
            "container_pipeline.py", "trna_groups.py", "merged_sites.py", "phase_exports.py")},
    }
    provenance_path = out / "provenance.json"
    if provenance_path.exists():
        if not args.resume or json.loads(provenance_path.read_text()) != provenance:
            raise ValueError("Output exists. --resume requires exactly the same inputs, settings, and software.")
    elif any(out.iterdir()):
        raise ValueError("Output directory must be empty for a new run")
    else:
        save(provenance_path, provenance)
    inputs = out / "inputs"
    inputs.mkdir(exist_ok=True)
    for name, filename in INPUT_FILES.items():
        if name not in source_paths:
            continue
        dest = inputs / filename
        if dest.exists():
            if sha(dest) != provenance["inputs"][name]["sha256"]:
                raise ValueError(f"Saved input was changed: {dest}")
        else:
            shutil.copyfile(source_paths[name], dest)
        setattr(args, name, dest)

    search_done = out / "search_completed.json"
    if search_done.exists():
        previous = json.loads(search_done.read_text())
        for name, digest in previous["output_sha256"].items():
            if not (out / name).is_file() or sha(out / name) != digest:
                raise ValueError(f"Saved output changed or missing: {name}")
        print("Search already complete. Checking saved outputs.", flush=True)
    else:
        run([decoy, "-ini", str(args.decoy_ini), "-in", str(args.reference_fasta),
             "-out", str(out / "target_decoy.fasta")], out / "decoy.log")
        command = [nase, "-ini", str(args.nase_ini), "-in", str(source_paths["mzml"]),
                   "-database", str(out / "target_decoy.fasta"), "-out", str(out / "search.mzTab"),
                   "-id_out", str(out / "search.idXML"), "-db_out", str(out / "search.oms"),
                   "-bedrmod_out", str(out / "search.bedrmod"), "-bedrmod_chebi_mapping", str(args.chebi_mapping)]
        record = run(command + overrides(args), out / "search.log")
        files = ("search.mzTab", "search.idXML", "search.oms", "search.bedrmod", "target_decoy.fasta")
        record["output_sha256"] = {name: sha(out / name) for name in files}
        save(search_done, record)

    projection = out / "projection"
    if not projection.exists():
        project([(sample_id, out / "search.oms")], projection, args)
    manifest_path = projection / "projection_manifest.json"
    manifest = json.loads(manifest_path.read_text())
    for name, digest in manifest["output_sha256"].items():
        if sha(projection / name) != digest:
            raise ValueError(f"Projection report changed: {name}")
    save(out / "completed.json", {"summary": manifest["summary"][sample_id],
                                  "projection_manifest_sha256": sha(manifest_path)})


if __name__ == "__main__":
    cli = parser()
    try:
        search(cli.parse_args())
    except (ValueError, OSError, RuntimeError, ET.ParseError, sqlite3.Error) as exc:
        cli.exit(2, f"ERROR: {exc}\n")
