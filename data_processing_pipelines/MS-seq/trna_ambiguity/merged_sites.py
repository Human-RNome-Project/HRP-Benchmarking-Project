#!/usr/bin/env python3
"""Project NASE tRNA mappings onto supplied cluster coordinates.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
import json
import math
from pathlib import Path
import re

from trna_groups import (json_cell, read_matches, spectrum_evidence,
                         unique_object, write_tsv)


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


MAPPING_COLUMNS = ('sample', 'spectrum', 'observation_id', 'match_id', 'sequence', 'charge',
                   'score', 'psm_q', 'oligo_q', 'is_top', 'accepted_spectrum', 'cluster_status',
                   'reference_member', 'gene_aliases_json', 'cluster', 'start_0based', 'end_exclusive',
                   'reference_fragment', 'positions_as_supplied_json', 'usable_merged_positions_json')
SPECTRUM_COLUMNS = ('sample', 'spectrum', 'observation_id', 'accepted', 'psm_q', 'cluster_status',
                    'clusters_json', 'unassigned_members_json', 'members_json', 'top_oligos_json',
                    'site_status', 'resolved_sites', 'unresolved_sites', 'ambiguous_label_sites', 'has_unprojected_residues')
SITE_COLUMNS = ('sample', 'spectrum', 'observation_id', 'cluster', 'merged_position', 'site_status',
                'observed_base_and_labels_json', 'supporting_alignments', 'total_alignments')
FREQUENCY_COLUMNS = ('sample', 'cluster', 'merged_position', 'merged_reference_base', 'member_base',
                     'eligible_observations', 'modified_observations', 'unmodified_observations',
                     'modified_fraction', 'counts_by_reported_modification_label_json',
                     'ambiguous_modification_label_observations')


def frequency_rows(sample, counts, coordinates):
    for (group, position, base), state in sorted(counts.items()):
        denominator = sum(state.values())
        labels = {code: state[code] for code in sorted(code for code in state if code)}
        yield dict(sample=sample, cluster=group, merged_position=position,
                   merged_reference_base=coordinates.merged[group][position-1], member_base=base,
                   eligible_observations=denominator, modified_observations=denominator-state[''],
                   unmodified_observations=state[''], modified_fraction=(denominator-state[''])/denominator,
                   counts_by_reported_modification_label_json=json_cell(labels),
                   ambiguous_modification_label_observations=state[None])


def report_sample(directory, sample, sequences, mapping, coordinates, cutoff, *, oms=None, report_dir=None):
    oms = directory/'search.oms' if oms is None else oms
    records, _, higher = read_matches(oms,sequences,mapping,allow_unassigned=True)
    evidence = spectrum_evidence(records,cutoff,higher)
    items = {item['key']: item for item in evidence}
    report = directory/'merged_sites' if report_dir is None else report_dir
    report.mkdir(parents=True, exist_ok=True)
    frequencies, cluster_counts = defaultdict(Counter), defaultdict(Counter)
    summary, spectra, sites, individual = Counter(), [], [], []
    top_projections = defaultdict(dict)
    for record in records:
        key = (record['input_file_id'], record['observation_id'])
        item = items[key]
        top = record['score'] == item['score']
        for place in record['mappings']:
            aligned = project_match(record,place,sequences,coordinates)
            member, start, end = place['member'], place['start'], place['end']
            if item['accepted'] and top:
                # Identical matches at a different charge or isotope use one placement.
                top_projections[key][(record['sequence'],member,start,end)] = aligned
            individual.append(dict(sample=sample, spectrum=record['spectrum_ref'],
                observation_id=record['observation_id'], match_id=record['id'], sequence=record['sequence'],
                charge=record['charge'], score=record['score'], psm_q=record['q_value'],
                oligo_q=record.get('oligo_q_value'), is_top=int(top), accepted_spectrum=int(item['accepted']),
                cluster_status=item['status'], reference_member=member, gene_aliases_json=json_cell(member.split('=')),
                cluster=place['group'], start_0based=start, end_exclusive=end,
                reference_fragment=sequences[member][start:end],
                positions_as_supplied_json=json_cell([r.projected_as_supplied for r in aligned]),
                usable_merged_positions_json=json_cell([r.position for r in aligned])))
    for item in evidence:
        first = item['top'][0]
        accepted = item['accepted']
        cluster_resolved = len(item['groups']) == 1 and not item['unassigned']
        resolved = unresolved = ambiguous_label = 0
        unprojected = False
        status = 'below_cutoff_or_unscored'
        if accepted:
            summary['accepted_spectra'] += 1
            summary['accepted_cluster_specific'] += cluster_resolved
            summary['accepted_cross_cluster'] += len(item['groups']) > 1
            summary['accepted_any_unassigned'] += bool(item['unassigned'])
            summary['accepted_unassigned_only'] += not item['groups']
            for group in item['groups']:
                cluster_counts[group]['compatible'] += 1
                cluster_counts[group]['specific'] += cluster_resolved
            status = 'cluster_unresolved'
        if accepted and cluster_resolved:
            group = item['groups'][0]
            alignments = list(top_projections[item['key']].values())
            unprojected = any(r.position is None for alignment in alignments for r in alignment)
            for site in resolve_sites(alignments):
                details = site['observed_states']
                if site['site_status'].startswith('resolved'):
                    base, code = details[0]
                    if len(details) > 1:
                        code = None
                        ambiguous_label += 1
                    frequencies[(group,site['merged_position'],base)][code] += 1
                    resolved += 1
                else:
                    unresolved += 1
                sites.append(dict(sample=sample, spectrum=first['spectrum_ref'], observation_id=first['observation_id'],
                    cluster=group, merged_position=site['merged_position'], site_status=site['site_status'],
                    observed_base_and_labels_json=json_cell(details), supporting_alignments=site['supporting_alignments'],
                    total_alignments=site['total_alignments']))
            status = ('unresolved' if not resolved else
                      'partially_resolved' if unresolved or unprojected else 'resolved')
            summary['accepted_cluster_specific_with_site_ambiguity'] += status != 'resolved'
        summary['resolved_site_observations'] += resolved
        summary['unresolved_site_observations'] += unresolved
        summary['ambiguous_label_site_observations'] += ambiguous_label
        spectra.append(dict(sample=sample, spectrum=first['spectrum_ref'], observation_id=first['observation_id'],
            accepted=int(accepted), psm_q=item['q_value'], cluster_status=item['status'],
            clusters_json=json_cell(item['groups']), unassigned_members_json=json_cell(item['unassigned']),
            members_json=json_cell(item['members']), top_oligos_json=json_cell(sorted({r['sequence'] for r in item['top']})),
            site_status=status, resolved_sites=resolved, unresolved_sites=unresolved,
            ambiguous_label_sites=ambiguous_label, has_unprojected_residues=int(unprojected)))
    write_tsv(report/'individual_mappings.tsv', MAPPING_COLUMNS, individual)
    write_tsv(report/'spectrum_evidence.tsv', SPECTRUM_COLUMNS, spectra)
    write_tsv(report/'site_observations.tsv', SITE_COLUMNS, sites)
    write_tsv(report/'merged_site_frequencies.tsv', FREQUENCY_COLUMNS, frequency_rows(sample,frequencies,coordinates))
    cluster_columns = ('cluster','compatible_spectra','cluster_specific_spectra')
    write_tsv(report/'cluster_evidence.tsv', cluster_columns, [
        dict(cluster=group, compatible_spectra=cluster_counts[group]['compatible'],
             cluster_specific_spectra=cluster_counts[group]['specific']) for group in sorted(coordinates.merged)])
    summary['target_matched_spectra'] = len(evidence)
    summary['site_base_rows'] = len(frequencies)
    summary['modification_positive_site_base_rows'] = sum(sum(c.values())>c[''] for c in frequencies.values())
    summary['accepted_spectra_all_top_oligo_q_le_005'] = len({
        item['key'] for item in evidence if item['accepted'] and all(
            r.get('oligo_q_value') is not None and r['oligo_q_value']<=.05 for r in item['top'])})
    summary['oligo_q_exported_matches'] = sum(r.get('oligo_q_value') is not None for r in records)
    return summary, frequencies
