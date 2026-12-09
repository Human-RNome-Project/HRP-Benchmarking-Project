#!/usr/bin/env python3
"""Run the pinned NASE search and project the resulting tRNA matches.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
import argparse
import fcntl
import json
import math
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

import neonase
from merged_sites import load_coordinates
from phase_exports import REFERENCE, project, reference_arguments, sha, valid_sample
from trna_groups import load_reference, validate_cutoff


PACKAGE = Path(__file__).resolve().parent
sys.path.insert(0, str(PACKAGE.parent))
from nase_runtime import check_decoy_ini, check_nase_ini, executable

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


def parser(*, enhanced=False):
    description = ("Run NeoNASE on mature tRNAs and export mappings, merged frequencies and the Phase 2 BED."
                   if enhanced else "Run classic NASE and project mature tRNA matches.")
    result = argparse.ArgumentParser(description=description)
    result.add_argument("mzml", type=Path)
    result.add_argument("--output-dir", type=Path, required=True)
    result.add_argument("--sample-id", help="Sample label (default: input filename without .mzML)")
    reference_arguments(result)
    result.add_argument("--min-coverage", type=validate_cutoff,
                        help="Backbone fragment coverage (0 disables; omitted uses the INI)")
    if enhanced:
        result.add_argument("fasta", type=Path, nargs="?", help="Optional mature tRNA FASTA matching the supplied maps")
        result.set_defaults(reference_fasta=None)
        profile = result.add_mutually_exclusive_group()
        profile.add_argument("--profile", choices=neonase.ACQUISITIONS, help="RNOme acquisition profile (default: 001)")
        profile.add_argument("--nase-ini", type=Path, help="Use a complete native NeoNASE parameter file")
        result.add_argument("--ms2-type", default="auto", choices=("auto", "profile", "centroid"),
                            help="Read mzML annotations by default. Supply a type for unannotated MS2.")
    else:
        result.add_argument("--nase-ini", type=Path, default=PROFILES / "classic/NASE.ini")
    result.add_argument("--decoy-ini", type=Path, default=PROFILES / "decoy_database.ini")
    if enhanced:
        result.set_defaults(chebi_mapping=None)
    else:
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


def run(command, log, *, env=None):
    print("Running", Path(command[0]).name, flush=True)
    start = time.monotonic()
    with log.open("w") as output:
        completed = subprocess.run(command, stdout=output, stderr=subprocess.STDOUT, env=env)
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


def validate_search_profile(path, *, enhanced=False):
    """Check that the profile retains top-score ties and estimates q-values."""
    mode = "trna" if enhanced else "trna-merged-classic"
    settings = check_nase_ini(path, enhanced=enhanced)
    fdr = settings.find("NODE[@name='fdr']")
    items = [] if fdr is None else fdr.findall("ITEM")
    parameters = {item.attrib["name"]: item.attrib["value"] for item in items}
    if float(parameters.get("cutoff", "1")) != 1:
        raise ValueError(f"{mode} requires fdr:cutoff=1 to retain top-score ties. "
                         "Use --q-cutoff to filter the projected report.")
    if not parameters.get("decoy_pattern"):
        raise ValueError(f"{mode} requires NASE target-decoy q-values. Set fdr:decoy_pattern in the profile.")


def search(args):
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    directory = os.open(out, os.O_RDONLY)
    try:
        try:
            fcntl.flock(directory, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError(f"Another search is using {out}") from exc
        return _search(args, out)
    finally:
        os.close(directory)


def select_neonase_inputs(args):
    if args.fasta is not None and args.reference_fasta is not None:
        raise ValueError("Supply the FASTA either positionally or via --reference-fasta, once.")
    args.reference_fasta = args.fasta or args.reference_fasta or REFERENCE / "reference.fasta"
    if args.nase_ini is None:
        args.nase_ini = neonase.ACQUISITIONS[args.profile] if args.profile else neonase.PROFILE
        args.profile = args.profile or "001"


def _search(args, out):
    enhanced = hasattr(args, "ms2_type")
    if enhanced:
        select_neonase_inputs(args)
    preset = getattr(args, "profile", None)
    if args.group_to_members is None and args.member_to_group.resolve() == REFERENCE / "member_to_group.json":
        args.group_to_members = REFERENCE / "group_to_members.json"
    source_paths = {name: getattr(args, name).resolve() for name in ("mzml", *INPUT_FILES)
                    if getattr(args, name) is not None}
    for name, path in source_paths.items():
        if not path.is_file():
            raise ValueError(f"Missing {name}: {path}")
    try:
        sequences, mapping, _, _ = load_reference(
            source_paths["reference_fasta"], source_paths["member_to_group"],
            source_paths.get("group_to_members"), allow_unassigned=True)
    except ValueError as exc:
        raise ValueError(f"{exc}. Use the matching mature tRNA reference and maps, "
                         "or trna-classic for a standalone FASTA.") from exc
    load_coordinates(source_paths["merged_reference"], source_paths["position_dict"], sequences, mapping,
                     verify_terminal_cca=True)
    validate_search_profile(source_paths["nase_ini"], enhanced=enhanced)
    check_decoy_ini(source_paths["decoy_ini"])
    sample_id = args.sample_id if args.sample_id is not None else args.mzml.stem
    if not valid_sample(sample_id):
        raise ValueError("Sample ID must be a nonempty filename stem and cannot be tRNA_with_multimap")
    nase = (str(neonase.PREFIX / "bin/NucleicAcidSearchEngine") if enhanced
            else executable("NucleicAcidSearchEngine"))
    decoy = executable("DecoyDatabase")

    command_overrides = overrides(args)
    if preset:
        command_overrides += ["-background:out", str(out / "excluded_background.tsv"),
                              "-rescoring:out_features", str(out / "percolator_features.tsv")]
    provenance = {
        "sample_id": sample_id,
        "inputs": {name: {"path": str(path), "sha256": sha(path)} for name, path in source_paths.items()},
        "q_cutoff": args.q_cutoff,
        "figure6c": args.figure6c,
        "search_overrides": command_overrides,
        "executables": {path: sha(Path(path)) for path in (nase, decoy)},
        "code_sha256": {name: sha(PACKAGE / name) for name in (
            "container_pipeline.py", "trna_groups.py", "merged_sites.py", "phase_exports.py")},
    }
    provenance["code_sha256"]["nase_runtime.py"] = sha(PACKAGE.parent / "nase_runtime.py")
    if enhanced:
        picker = str(neonase.PREFIX / "bin/PeakPickerHiRes")
        counts = neonase.ms2_types(source_paths["mzml"])
        acquisition = neonase.preparation(counts, args.ms2_type)
        provenance.update(engine="NeoNASE", profile=preset, ms2_type=args.ms2_type,
                          ms2_annotations=counts, ms2_preparation=acquisition,
                          runtime_manifest_sha256=sha(neonase.PREFIX / "sha256sums"))
        provenance["code_sha256"]["neonase.py"] = sha(PACKAGE / "neonase.py")
        provenance["executables"][picker] = sha(Path(picker))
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
        search_input = source_paths["mzml"]
        env = neonase.environment() if enhanced else None
        if enhanced and acquisition == "profile":
            centroid = out / "centroid_ms2.mzML"
            picker_args = ["-threads", str(args.threads)] if args.threads is not None else []
            run([picker, "-in", str(search_input), "-out", str(centroid),
                 "-algorithm:ms_levels", "2", *picker_args], out / "centroid.log", env=env)
            search_input = centroid
        command = [nase, "-ini", str(args.nase_ini), "-in", str(search_input),
                   "-database", str(out / "target_decoy.fasta"), "-out", str(out / "search.mzTab"),
                   "-id_out", str(out / "search.idXML"), "-db_out", str(out / "search.oms")]
        files = ("search.mzTab", "search.idXML", "search.oms", "target_decoy.fasta")
        if not enhanced:
            command += ["-bedrmod_out", str(out / "search.bedrmod"), "-bedrmod_chebi_mapping", str(args.chebi_mapping)]
            files += ("search.bedrmod",)
        # Native bedRMod requires a registered, chemically specific MODOMICS
        # name. The enhanced workflow exports ambiguity-aware BEDs from OMS.
        record = run(command + command_overrides, out / "search.log", env=env)
        if enhanced:
            if acquisition == "profile":
                files += ("centroid_ms2.mzML",)
            if preset:
                files += tuple(name for name in ("excluded_background.tsv", "percolator_features.tsv")
                               if (out / name).is_file())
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
    summary = manifest["summary"][sample_id]
    summary.setdefault("accepted_spectra", 0)
    completion = {"summary": summary, "projection_manifest_sha256": sha(manifest_path)}
    if enhanced:
        completion["rescoring"] = neonase.scoring_summary(out / "search.log")
    save(out / "completed.json", completion)


def main(*, enhanced=False):
    cli = parser(enhanced=enhanced)
    try:
        search(cli.parse_args())
    except (ValueError, OSError, RuntimeError, ET.ParseError, sqlite3.Error) as exc:
        cli.exit(2, f"ERROR: {exc}\n")


if __name__ == "__main__":
    main()
