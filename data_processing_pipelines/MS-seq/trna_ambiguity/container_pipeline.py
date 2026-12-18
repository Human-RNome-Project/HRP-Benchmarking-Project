#!/usr/bin/env python3
"""Run the pinned NASE search and project the resulting tRNA matches.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
import argparse
import math
from pathlib import Path
import sqlite3
import subprocess
import sys
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

import neonase
from phase_exports import figure_cutoff, project, reference_arguments, reference_data, staged_output, valid_sample
from trna_groups import validate_cutoff


PACKAGE = Path(__file__).resolve().parent
sys.path.insert(0, str(PACKAGE.parent))
from nase_runtime import check_decoy_ini, check_nase_ini, executable

PROFILES = PACKAGE.parent / "NASE_tRNA"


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
    description = ("Run NeoNASE and write <sample>.bedrmod. Specify both mass tolerances, a profile "
                   "or a NeoNASE INI. By default, use the bundled human tRNA reference and cluster maps. "
                   "Use --no-merge for individual tRNAs." if enhanced else
                   "Run classic NASE and project mature tRNA matches.")
    result = argparse.ArgumentParser(description=description)
    result.add_argument("mzml", type=Path)
    result.add_argument("--output-dir", type=Path, required=True)
    result.add_argument("--sample-id", help="Sample label (default: input filename without .mzML)")
    reference_arguments(result)
    result.add_argument("--min-coverage", type=validate_cutoff,
                        help="Backbone fragment coverage (0 disables; omitted uses the INI)")
    if enhanced:
        result.add_argument("fasta", type=Path, nargs="?", help="Same as --reference-fasta")
        profile = result.add_mutually_exclusive_group()
        profile.add_argument("--profile", choices=neonase.ACQUISITIONS, help="Use the settings of a specific RNOme acquisition")
        profile.add_argument("--nase-ini", type=Path, help="Use a complete native NeoNASE parameter file")
        result.add_argument("--ms2-type", default="auto", choices=("auto", "profile", "centroid"),
                            help="Read mzML annotations by default. Supply a type for unannotated MS2.")
    else:
        result.add_argument("--nase-ini", type=Path, default=PROFILES / "classic/NASE.ini")
    result.add_argument("--decoy-ini", type=Path, default=PROFILES / "decoy_database.ini")
    result.add_argument("--precursor-tolerance", type=nonnegative_float, metavar="PPM",
                        help="Override the precursor tolerance in ppm")
    result.add_argument("--product-tolerance", type=nonnegative_float, metavar="PPM",
                        help="Override the fragment tolerance in ppm")
    result.add_argument("--threads", type=thread_count, help="Search threads (0 uses all available cores)")
    return result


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


def check_output_paths(path, settings):
    for item in settings.iter("ITEM"):
        if (item.get("type") == "output-file" or item.get("name") == "log") and item.get("value"):
            raise ValueError(f"Remove the output path for {item.get('name')} in {path}. Use --output-dir.")


def validate_search_profile(path, *, enhanced=False):
    """Check that the profile retains top-score ties and estimates q-values."""
    mode = "trna" if enhanced else "trna-merged-classic"
    settings = check_nase_ini(path, enhanced=enhanced)
    check_output_paths(path, settings)
    fdr = settings.find("NODE[@name='fdr']")
    items = [] if fdr is None else fdr.findall("ITEM")
    parameters = {item.attrib["name"]: item.attrib["value"] for item in items}
    if float(parameters.get("cutoff", "1")) != 1:
        raise ValueError(f"{mode} requires fdr:cutoff=1 to retain top-score ties. "
                         "Use consensus --q-score to filter merged bedRMod.")
    if not parameters.get("decoy_pattern"):
        raise ValueError(f"{mode} requires NASE target-decoy q-values. Set fdr:decoy_pattern in the profile.")


def select_neonase_inputs(args):
    if args.fasta is not None and args.reference_fasta is not None:
        raise ValueError("Supply the FASTA either positionally or via --reference-fasta, once.")
    args.reference_fasta = args.fasta or args.reference_fasta
    if args.profile is not None:
        args.nase_ini = neonase.ACQUISITIONS[args.profile]
    elif args.nase_ini is None:
        if args.precursor_tolerance is None or args.product_tolerance is None:
            raise ValueError("Specify --precursor-tolerance and --product-tolerance in ppm, "
                             "or supply --profile or --nase-ini.")
        args.nase_ini = neonase.PROFILE


def search(args):
    enhanced = hasattr(args, "ms2_type")
    if enhanced:
        select_neonase_inputs(args)
    sample = args.sample_id if args.sample_id is not None else args.mzml.stem
    if not valid_sample(sample):
        raise ValueError("Sample ID must be a nonempty filename stem and cannot be tRNA_with_multimap")
    figure_cutoff(args)
    reference = reference_data(args)
    validate_search_profile(args.nase_ini, enhanced=enhanced)
    check_output_paths(args.decoy_ini, check_decoy_ini(args.decoy_ini))
    for path in (args.mzml, args.chebi_mapping):
        if not path.is_file():
            raise ValueError(f"Missing input: {path}")

    decoy = executable("DecoyDatabase")
    nase = (str(neonase.PREFIX / "bin/NucleicAcidSearchEngine") if enhanced
            else executable("NucleicAcidSearchEngine"))
    env = neonase.environment() if enhanced else None
    with staged_output(args.output_dir, [sample], args.figure6c) as stage, TemporaryDirectory() as temp:
        work = Path(temp)
        search_input = args.mzml
        if enhanced and neonase.preparation(neonase.ms2_types(args.mzml), args.ms2_type) == "profile":
            search_input = work / "centroid_ms2.mzML"
            threads = ["-threads", str(args.threads)] if args.threads is not None else []
            subprocess.run([neonase.PREFIX / "bin/PeakPickerHiRes", "-in", args.mzml, "-out", search_input,
                            "-algorithm:ms_levels", "2", *threads], check=True, env=env)

        # DecoyDatabase and the exporter must see the same RNA sequences and IDs.
        fasta = work / "reference.fasta"
        fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in reference[0].items()))
        database = work / "target_decoy.fasta"
        subprocess.run([decoy, "-ini", args.decoy_ini, "-in", fasta, "-out", database], check=True)
        oms = work / "search.oms"
        subprocess.run([nase, "-ini", args.nase_ini, "-in", search_input,
                        "-database", database, "-out", work / "search.mzTab", "-db_out", oms,
                        *overrides(args)], check=True, env=env)
        project([(sample, oms)], stage, args, reference)
    print(f"bedRMod output: {args.output_dir / (sample + '.bedrmod')}")


def main(*, enhanced=False):
    cli = parser(enhanced=enhanced)
    try:
        search(cli.parse_args())
    except (ValueError, OSError, RuntimeError, ET.ParseError, sqlite3.Error, subprocess.CalledProcessError) as exc:
        cli.exit(2, f"ERROR: {exc}\n")


if __name__ == "__main__":
    main()
