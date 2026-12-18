#!/usr/bin/env python3
"""Report predefined tRNA groups without discarding member-level mappings.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
from __future__ import annotations

from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import sqlite3
import sys


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key: {key}")
        result[key] = value
    return result


def read_fasta(fasta):
    sequences = {}
    name = None
    for line in Path(fasta).read_text().splitlines():
        if not line.strip():
            continue
        if line.startswith(">"):
            if not line[1:].strip():
                raise ValueError("Missing FASTA identifier")
            name = line[1:].split()[0]
            if name in sequences:
                raise ValueError(f"Duplicate FASTA identifier: {name}")
            sequences[name] = ""
        elif name is None:
            raise ValueError("Sequence before first FASTA header")
        else:
            sequences[name] += line.strip()
    if any("T" in seq for seq in sequences.values()):
        print(f"Converting T to U for RNA search in {fasta}", file=sys.stderr)
        sequences = {name: seq.replace("T", "U") for name, seq in sequences.items()}
    if not sequences or any(not seq or set(seq) - set("ACGU") for seq in sequences.values()):
        raise ValueError("Reference must contain nonempty, unmodified A/C/G/U or A/C/G/T sequences")
    return sequences


def group_mapping(path):
    """Read Alex's cluster FASTA headers and lists of member accessions."""
    groups = json.loads(Path(path).read_text(), object_pairs_hook=unique_object)
    if not isinstance(groups, dict) or not groups:
        raise ValueError("Expected a JSON object of cluster names and member lists")
    mapping, seen = {}, set()
    for header, members in groups.items():
        group = header.split()[0] if header.strip() else ""
        if not group or group in seen:
            raise ValueError(f"Missing or duplicate cluster ID: {header}")
        seen.add(group)
        if not isinstance(members, list) or not members:
            raise ValueError(f"Invalid member list for {group}")
        for member in members:
            if not isinstance(member, str) or not member or member in mapping:
                raise ValueError(f"Invalid or duplicate member in {group}: {member}")
            mapping[member] = group
    return mapping


def load_reference(fasta, member_to_group, group_to_members=None, *, allow_unassigned=False):
    """Accept either direction of the group map and check both when provided."""
    sequences = read_fasta(fasta)
    reverse = group_mapping(group_to_members) if group_to_members is not None else None
    if member_to_group is None:
        mapping = reverse
    else:
        mapping = json.loads(Path(member_to_group).read_text(), object_pairs_hook=unique_object)
        if reverse is not None and reverse != mapping:
            raise ValueError("Reverse mapping disagrees with member-to-group mapping")
    if (not isinstance(mapping, dict) or not mapping or mapping.keys() - sequences.keys()
            or (not allow_unassigned and mapping.keys() != sequences.keys())):
        raise ValueError("Group mapping keys must match the FASTA identifiers exactly")
    if any(not isinstance(g, str) or not g or any(c in g for c in "\t\n\r;|") for g in mapping.values()):
        raise ValueError("Group names must be nonempty strings without tabs, newlines, ';' or '|'")
    groups = defaultdict(list)
    for member, group in mapping.items():
        groups[group].append(member)
    aliases = {}
    for member in sequences:
        for alias in member.split("="):
            if alias in aliases:
                raise ValueError(f"Duplicate individual tRNA identifier: {alias}")
            aliases[alias] = member
    return sequences, mapping, dict(groups), aliases


def write_tsv(path, columns, rows):
    with Path(path).open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def validate_cutoff(value):
    value = float(value)
    if not math.isfinite(value) or not 0 <= value <= 1:
        raise ValueError("q cutoff must be finite and between 0 and 1")
    return value


def read_matches(oms, sequences, mapping, *, allow_unassigned=False):
    """Read OMS without changing it; fail rather than invent unmapped groups."""
    connection = sqlite3.connect(Path(oms).resolve().as_uri() + "?mode=ro", uri=True)
    connection.row_factory = sqlite3.Row
    try:
        if connection.execute("PRAGMA quick_check").fetchone()[0] != "ok":
            raise ValueError(f"Invalid OMS database: {oms}")
        if not connection.execute("SELECT 1 FROM ID_ObservationMatch LIMIT 1").fetchone():
            return [], None, True
        types = {row["name"]: (row["id"], bool(row["higher_better"])) for row in connection.execute(
            "SELECT s.id, c.name, s.higher_better FROM ID_ScoreType s JOIN CVTerm c ON c.id=s.cv_term_id")}
        primary = [s for s in ("MVH score", "hyperscore", "RNA route score") if s in types]
        if len(primary) != 1 or "PSM-level q-value" not in types:
            raise ValueError("Expected one NASE score and PSM-level q-values in OMS")
        score_name = primary[0]
        score_id, higher_better = types[score_name]
        q_id, q_higher = types["PSM-level q-value"]
        oligo_q_id = types.get("oligo-level q-value", (None, False))[0]
        if q_higher:
            raise ValueError("q-value score has incorrect direction")
        scores = defaultdict(dict)
        for row in connection.execute("SELECT * FROM ID_ObservationMatch_AppliedProcessingStep ORDER BY processing_step_order"):
            if row["score_type_id"] in (score_id, q_id, oligo_q_id):
                scores[row["parent_id"]][row["score_type_id"]] = row["score"]
        parents = {row["id"]: dict(row) for row in connection.execute("SELECT * FROM ID_ParentSequence")}
        # Final NeoNASE exports usually drop background parents. If retained,
        # identify them by the annotation written by NASE, independent of naming.
        has_meta = connection.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='ID_ParentSequence_MetaInfo'"
        ).fetchone()
        background_ids = set()
        if has_meta:
            background_ids = {row[0] for row in connection.execute(
                "SELECT parent_id FROM ID_ParentSequence_MetaInfo WHERE name='NASE:background' AND value='true'")}
        for key, parent in parents.items():
            if key in background_ids:
                continue
            if not parent["is_decoy"]:
                accession = parent["accession"]
                if accession not in sequences or (not allow_unassigned and accession not in mapping):
                    raise ValueError(f"Target accession missing from supplied groups: {accession}")
                if parent["sequence"] != sequences[accession]:
                    raise ValueError(f"Search/reference sequence mismatch: {accession}")
        matches_by_molecule = defaultdict(list)
        for row in connection.execute("SELECT * FROM ID_ParentMatch"):
            parent = parents[row["parent_id"]]
            if parent["is_decoy"] or row["parent_id"] in background_ids:
                continue
            accession = parent["accession"]
            start, end = row["start_pos"], row["end_pos"]
            if not isinstance(start, int) or not isinstance(end, int) or not 0 <= start <= end < len(sequences[accession]):
                raise ValueError(f"Invalid member coordinates for {accession}: {start}, {end}")
            matches_by_molecule[row["molecule_id"]].append({
                "member": accession, "group": mapping.get(accession),
                "start": start, "end": end + 1,
            })
        query = """SELECT m.id, m.identified_molecule_id AS molecule_id, m.observation_id,
                          m.charge, m.adduct_id, i.identifier AS sequence, o.data_id AS spectrum_ref,
                          o.input_file_id, o.rt, o.mz
                   FROM ID_ObservationMatch m
                   JOIN ID_IdentifiedMolecule i ON i.id=m.identified_molecule_id
                   JOIN ID_Observation o ON o.id=m.observation_id
                   ORDER BY o.id, m.id"""
        intensities = {}
        if connection.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='ID_Observation_MetaInfo'"
        ).fetchone():
            intensities = {obs: float(value) for obs, value in connection.execute(
                "SELECT parent_id, value FROM ID_Observation_MetaInfo WHERE name='precursor_intensity'"
            ) if value is not None}
        records = []
        for row in connection.execute(query):
            record = dict(row)
            record["precursor_intensity"] = intensities.get(record["observation_id"], 1.0)
            record["mappings"] = sorted(matches_by_molecule[record["molecule_id"]],
                                         key=lambda p: (p["group"] or "", p["member"], p["start"], p["end"]))
            if not record["mappings"]:
                continue  # Decoy-only matches never become biological group evidence.
            record["score"] = scores[record["id"]].get(score_id)
            record["q_value"] = scores[record["id"]].get(q_id)
            if oligo_q_id is not None:
                record["oligo_q_value"] = scores[record["id"]].get(oligo_q_id)
            if record["score"] is None or not math.isfinite(record["score"]):
                raise ValueError(f"Missing/nonfinite NASE score for match {record['id']}")
            q = record["q_value"]
            if q is not None and (not math.isfinite(q) or not 0 <= q <= 1):
                raise ValueError(f"Invalid q-value for match {record['id']}")
            records.append(record)
        return records, score_name, higher_better
    finally:
        connection.close()


def spectrum_evidence(records, cutoff, higher_better=True):
    """One observation contributes once, with the union of its best tied hits."""
    validate_cutoff(cutoff)
    grouped = defaultdict(list)
    for record in records:
        grouped[(record["input_file_id"], record["observation_id"])].append(record)
    output = []
    for key, candidates in sorted(grouped.items()):
        best = (max if higher_better else min)(r["score"] for r in candidates)
        top = [r for r in candidates if r["score"] == best]
        qvalues = [r["q_value"] for r in top if r["q_value"] is not None]
        # NASE top_hits=1 assigns a q-value to a single representative per
        # spectrum. Other exact-score ties remain possible explanations, not
        # extra identifications. Never fabricate per-match q-values for them.
        eligible = bool(qvalues) and max(qvalues) <= cutoff
        # All equal-score alternatives remain in the ambiguity set, even if an
        # input exporter omitted a q-value on one of those alternatives.
        groups = sorted({p["group"] for r in top for p in r["mappings"] if p["group"] is not None})
        unassigned = sorted({p["member"] for r in top for p in r["mappings"] if p["group"] is None})
        members = sorted({p["member"] for r in top for p in r["mappings"]})
        output.append({"key": key, "top": top, "accepted": eligible, "score": best,
                       "q_value": max(qvalues) if qvalues else None,
                       "groups": groups, "members": members,
                       "unassigned": unassigned,
                       "status": "unassigned_only" if not groups else
                       "cross_group_ambiguous" if len(groups) > 1 else
                       "ambiguous_with_unassigned" if unassigned else
                       ("within_group_ambiguous" if len(members) > 1 or "=" in members[0]
                        else "single_member")})
    return output
