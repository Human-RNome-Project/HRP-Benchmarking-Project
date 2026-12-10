"""Write per-recording tRNA fragments using the RNOme rRNA bedRMod conventions.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
from collections import Counter
import csv
import math

from merged_sites import parse_residues


def placements(match, sequences, coordinates):
    """Collapse identical projected placements of one OMS match, retaining distinct loci."""
    destinations = set()
    for hit in match["mappings"]:
        group = hit["group"]
        if group is None:
            continue
        member = hit["member"]
        interval = slice(hit["start"], hit["end"])
        bases = sequences[member][interval]
        labels = parse_residues(match["sequence"], bases)
        # Pair each residue with its own coordinate before skipping gaps.
        residues = tuple(
            (pos, label or base, base)
            for pos, label, base in zip(coordinates.positions[member][interval], labels, bases, strict=True)
            if pos is not None
        )
        if residues:
            destinations.add((group, residues))
    return destinations


def write_bedrmod(path, records, sequences, coordinates, chebi_mapping):
    """Use only the match's own assigned q-value, without a reporting cutoff."""
    with chebi_mapping.open(encoding="utf-8-sig", newline="") as stream:
        ids = {row["name"]: int(row["chebi_id"].removeprefix("CHEBI:"))
               for row in csv.DictReader(stream)}
    total, by_code = Counter(), Counter()
    rows, origins = [], {}
    stats = dict(scored_matches=0, mapped_matches=0, placements=0)
    for match in records:
        q = match["q_value"]
        if q is None:
            continue
        stats["scored_matches"] += 1
        mapped = placements(match, sequences, coordinates)
        if not mapped:
            continue
        stats["mapped_matches"] += 1
        stats["placements"] += len(mapped)
        intensity = match["precursor_intensity"]
        coverage = max(1, math.floor(intensity + 0.5)) if math.isfinite(intensity) else 1
        for group, residues in mapped:
            # One-based inclusive bounds can span a gap. Emit only observed residues.
            first, last = str(residues[0][0]), str(residues[-1][0])
            for pos, code, base in residues:
                if code not in ids:
                    raise ValueError(f"No ChEBI ID for {code} in {chebi_mapping}")
                if origins.setdefault(code, base) != base:
                    raise ValueError(f"Conflicting precursor bases for {code}")
                total[group, pos] += 1
                by_code[group, pos, code] += 1
                rows.append((group, pos, code, q, coverage, len(mapped), first, last))

    rows.sort()
    names = dict.fromkeys(f"{ids[code]}:{code}:{origins[code]}" for _, _, code, *_ in rows)
    with path.open("x", encoding="utf-8", newline="") as stream:
        stream.write("#fileformat=bedRModv2\n#organism=9606\n#modification_type=RNA\n")
        stream.write("#modification_names=" + ",".join(names) + "\n")
        stream.write("#assembly=GRCh38\n#annotation_source=gtrnadb\n#annotation_version=2.0\n"
                     "#sequencing_platform=ddMS2\n#basecalling=NASE\n#bioinformatics_workflow=NA\n"
                     "#experiment=NA\n#external_source=NA\n"
                     "#chrom chromStart chromEnd name score strand thickStart thickEnd itemRgb "
                     "coverage frequency unique_mapping frag_start frag_end\n")
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        for group, pos, code, q, coverage, multiplicity, first, last in rows:
            percent = math.floor(100 * by_code[group, pos, code] / total[group, pos] + 0.5)
            writer.writerow([group, pos-1, pos, ids[code], format(q, ".6g"), "+", pos-1, pos,
                             "0,0,0", coverage, percent, multiplicity, first, last])
    return dict(stats, rows=len(rows))
