#!/usr/bin/env python3
"""Project NASE tRNA mappings onto supplied cluster coordinates.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
from dataclasses import dataclass
import json
import math
import re

from trna_groups import unique_object


@dataclass(frozen=True)
class Residue:
    position: int | None
    projected_as_supplied: int | None
    base: str
    modification: str


@dataclass(frozen=True)
class Coordinates:
    merged: dict
    positions: dict
    uncertain: dict


def load_coordinates(merged, position_map, sequences, groups, *, verify_terminal_cca=False):
    merged_sequences = {}
    for entry in merged.read_text().split('>')[1:]:
        header, *lines = entry.splitlines()
        group = header.split()[0]
        if group in merged_sequences:
            raise ValueError(f'Duplicate merged reference: {group}')
        merged_sequences[group] = ''.join(''.join(lines).split()).upper().replace('T', 'U')
    if set(merged_sequences) != set(groups.values()):
        raise ValueError('Merged reference IDs must match the group IDs')
    source = json.loads(position_map.read_text(), object_pairs_hook=unique_object)
    if set(source) != set(groups):
        raise ValueError('Position dictionary must cover precisely the assigned members')
    projection, uncertain = {}, {}
    for member, coordinates in source.items():
        length = len(sequences[member])
        if set(coordinates) != {str(p) for p in range(1, length + 1)}:
            raise ValueError(f'Position keys do not match member length: {member}')
        projection[member] = []
        for i in range(1, length + 1):
            value = coordinates[str(i)]
            if isinstance(value, float) and math.isnan(value):
                value = None
            if value is not None and type(value) is not int:
                raise ValueError(f'Expected integer or null coordinate: {member}:{i}')
            projection[member].append(value)
        merged_seq = merged_sequences[groups[member]]
        actual = [p for p in projection[member] if p is not None]
        if actual != sorted(set(actual)) or any(not 1 <= p <= len(merged_seq) for p in actual):
            raise ValueError(f'Non-monotone or out-of-range projection: {member}')
        if verify_terminal_cca and sequences[member].endswith('CCA') and merged_seq.endswith('CCA'):
            expected = range(len(merged_seq) - 2, len(merged_seq) + 1)
            for index, expected_position in enumerate(expected, length - 3):
                if projection[member][index] != expected_position:
                    uncertain.setdefault(member, set()).add(index)
    return Coordinates(merged_sequences, projection, uncertain)


def parse_residues(oligo, reference_fragment):
    """Follow NASequence::toString, including the single-character D and Q codes."""
    tokens = re.findall(r'\[[^\[\]]+\]|[^\[\]]', oligo)
    if ''.join(tokens) != oligo:
        raise ValueError(f'Invalid modification syntax: {oligo}')
    if tokens and (tokens[0] in ('p', '*') or tokens[0].startswith("[5'-")):
        tokens.pop(0)
    if tokens and (tokens[-1] in ('p', 'c') or tokens[-1].startswith("[3'-")):
        tokens.pop()
    if len(tokens) != len(reference_fragment):
        raise ValueError(f'Oligo {oligo} cannot be aligned to {reference_fragment}')
    states = []
    for token, base in zip(tokens, reference_fragment, strict=True):
        if token in 'ACGU':
            if token != base:
                raise ValueError(f'Base mismatch: {oligo} against {reference_fragment}')
            states.append('')
        else:
            states.append(token.removeprefix('[').removesuffix(']'))
    return states


def project_match(match, placement, sequences, coordinates):
    member = placement['member']
    start, end = placement['start'], placement['end']
    fragment = sequences[member][start:end]
    states = parse_residues(match['sequence'], fragment)
    positions = coordinates.positions.get(member)
    uncertain = coordinates.uncertain.get(member, ())
    aligned = []
    for i, (base, code) in enumerate(zip(fragment, states, strict=True), start):
        supplied = positions[i] if positions is not None else None
        aligned.append(Residue(None if i in uncertain else supplied, supplied, base, code))
    return aligned


def resolve_sites(alignments):
    """Intersect site evidence over all plausible top-score alignments of one spectrum."""
    candidates = [{residue.position: (offset,residue) for offset, residue in enumerate(alignment)
                   if residue.position is not None}
                  for alignment in alignments]
    for position in sorted(set().union(*candidates)):
        aligned = [candidate[position] for candidate in candidates if position in candidate]
        supporting = [residue for offset,residue in aligned]
        details = sorted({(r.base, r.modification) for r in supporting})
        if len(supporting) != len(candidates):
            status = 'ambiguous_coordinate'
        elif len({offset for offset,residue in aligned}) != 1:
            status = 'ambiguous_fragment_offset'
        elif len({r.base for r in supporting}) != 1:
            status = 'ambiguous_member_base'
        elif len({bool(r.modification) for r in supporting}) != 1:
            status = 'ambiguous_modification_presence'
        else:
            status = 'resolved' if len(details) == 1 else 'resolved_presence_ambiguous_label'
        yield dict(merged_position=position, site_status=status, observed_states=details,
                   supporting_alignments=len(supporting), total_alignments=len(candidates))
