#!/usr/bin/env python3
"""Write one fragment bedRMod per OMS recording, with optional Figure 6C tracks.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
import argparse
import sqlite3
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
import os
from pathlib import Path
import tempfile

from merged_bedrmod import write_bedrmod
from merged_sites import Coordinates, load_coordinates, project_match, resolve_sites
from trna_groups import load_reference, read_fasta, read_matches, spectrum_evidence, validate_cutoff, write_tsv

REFERENCE = Path(__file__).resolve().parent/'reference'
CHEBI = REFERENCE.parent.parent / 'NASE_tRNA/ChEBI_ID_RNA_mods_compatible.csv'
BED_CORE = 'chrom chromStart chromEnd name score strand thickStart thickEnd itemRgb coverage frequency'


def phase_label(label):
    if label in {'mA?', 'mC?', 'mG?', 'mU?'}:
        return 'mx' + label[1]
    return label


def rows_for_bed(path, columns, rows, metadata):
    with path.open('w', newline='') as stream:
        stream.write('#fileformat=bedRModv2\n')
        stream.write('#rnome_reference_coordinates=merged tRNA FASTA; BED sites 0-based half-open\n')
        for key, value in metadata.items():
            stream.write(f'#{key}={value}\n')
        stream.write('#' + '\t'.join(columns.split()) + '\n')
        csv.writer(stream, delimiter='\t', lineterminator='\n').writerows(rows)


def bed_site(group, pos, label, q, count, level):
    start = pos - 1
    return (group, start, pos, label, format(q, '.12g'), '+', start, pos, '0,0,0',
            count, format(level, '.12g'))


def contiguous(positions):
    """Produce 0-based inclusive fragment bounds without filling gaps."""
    start = previous = None
    for current in sorted(set(positions)):
        if previous is not None and current != previous + 1:
            yield start - 1, previous - 1
            start = None
        if start is None:
            start = current
        previous = current
    if start is not None:
        yield start - 1, previous - 1


def supports_fragment_coverage(status):
    """The placements agree on the coordinate, fragment offset and member base."""
    return status in {'resolved', 'resolved_presence_ambiguous_label',
                      'ambiguous_modification_presence'}


def figure_observation(group, alignments, mapping_count, obs, q, counts, support, fragments):
    """Preserve the manuscript's tied-spectrum rules only for the optional plot."""
    covered = set()
    if mapping_count == 1:
        for site in resolve_sites(alignments):
            pos = site['merged_position']
            if supports_fragment_coverage(site['site_status']):
                covered.add(pos)
            if site['site_status'].startswith('resolved'):
                states = site['observed_states']
                base, label = states[0]
                code = phase_label(label) if len(states) == 1 else None
                counts[group, pos, base][code] += 1
                if label:
                    key = group, pos, base, code
                    support[key] = min(q, support.get(key, q))
    for alignment in alignments:
        anchors = {r.position: r.base for r in alignment
                   if r.position is not None and (mapping_count > 1 or r.position in covered)}
        for left, right in contiguous(anchors):
            fragments[group, left, right, anchors[left+1], mapping_count][obs] = q


def figure_tracks(path, records, higher, sequences, coordinates, cutoff, counts, support):
    fragments = defaultdict(dict)
    for item in spectrum_evidence(records, cutoff, higher):
        if not item['accepted']:
            continue
        mapping_count = len(item['groups']) + len(item['unassigned'])
        by_group = defaultdict(list)
        for record in item['top']:
            for hit in record['mappings']:
                if hit['group'] is not None:
                    by_group[hit['group']].append(project_match(record, hit, sequences, coordinates))
        for group, alignments in by_group.items():
            figure_observation(group, alignments, mapping_count, item['key'], item['q_value'],
                               counts, support, fragments)
    phase3_fragments(path, fragments, cutoff)


def phase3_fragments(path, fragments, cutoff):
    def rows():
        for key in sorted(fragments, key=lambda x: (x[4] > 1, x)):
            group, left, right, base, mapping_count = key
            observations = fragments[key]
            yield (*bed_site(group, left+1, base, min(observations.values()), len(observations), 100),
                   mapping_count, left, right)

    rows_for_bed(path, BED_CORE+' multi_mapping frag_start frag_end', rows(), {
        'score': 'minimum supporting PSM q-value; lower is better',
        'coverage': 'accepted spectra for this projected fragment segment',
        'frequency': '100 marks fragment coverage in this Figure 6C track',
        'frag_bounds': '0-based inclusive, as consumed by Figure 6C; gaps split segments',
        'coverage_policy': 'modification localization ties retain backbone coverage; segment spans are not molecular lengths',
        'multi_mapping': 'possible clusters plus unassigned members; 1 means cluster-specific',
        'psm_q_cutoff': cutoff})


def phase3_sites(path, counts, support, cutoff):
    """Figure 6C draws one modification overlay per reference coordinate."""
    by_site = defaultdict(dict)
    for (group, pos, base), state in counts.items():
        if sum(state.values()) > state['']:
            by_site[group, pos][base] = state
    rows, omitted = [], []
    for (group, pos), bases in sorted(by_site.items()):
        if len(bases) != 1:
            omitted.append(dict(cluster=group, merged_position=pos, bases=','.join(sorted(bases))))
            continue
        base, state = next(iter(bases.items()))
        codes = {phase_label(code) if code is not None else None for code, n in state.items() if code != '' and n}
        label = next(iter(codes)) if len(codes) == 1 and None not in codes else 'mx'+base
        q = min(support[group, pos, base, code] for code in codes)
        total = sum(state.values())
        row = bed_site(group, pos, label, q, total, 100*(total-state[''])/total)
        # Figure 6C's 16-column site overlay swaps score and strand relative to BED.
        rows.append((*row[:4],row[5],row[4],*row[6:],'.','.',1,'.','.'))
    rows_for_bed(path, ('chrom chromStart chromEnd name strand score thickStart thickEnd itemRgb '
                        'coverage frequency frequency_std score_std multi_mapping overlap_perc overlap'), rows, {
        'score': 'minimum supporting PSM q-value; lower is better',
        'frequency': '100 times the modified spectrum fraction at this cluster, position and member base',
        'rnome_site_overlay': 'MS-only input for Figure 6C; multiple modification labels at one base render as mxA/mxC/mxG/mxU',
        'psm_q_cutoff': cutoff})
    write_tsv(path.with_name('figure6c_omitted_mixed_base_sites.tsv'), ('cluster','merged_position','bases'), omitted)


@contextmanager
def staged_output(output, samples, figure):
    """Keep partial results private and allow different samples to share a directory."""
    output.mkdir(parents=True, exist_ok=True)
    names = [f'{sample}.bedrmod' for sample in samples]
    if figure:
        names.append('phase3')
    for name in names:
        if (output / name).exists():
            raise ValueError(f'Output already exists: {output / name}')
    with tempfile.TemporaryDirectory(prefix='.trna-', dir=output) as temp:
        stage = Path(temp)
        yield stage
        for name in names:
            if name == 'phase3':
                (stage / name).rename(output / name)
            else:
                os.link(stage / name, output / name)


def valid_sample(sample):
    return (bool(sample) and Path(sample).name == sample
            and sample not in {'.','..','tRNA_with_multimap'} and not any(c in sample for c in '\t\n\r'))


def sample_input(value):
    sample, separator, path = value.partition('=')
    if not separator or not valid_sample(sample) or not path:
        raise argparse.ArgumentTypeError('Expected SAMPLE=path/to/search.oms with a plain sample identifier')
    return sample, Path(path)


def reference_arguments(parser):
    parser.add_argument('--reference-fasta', type=Path,
                        help='Individual tRNA FASTA (T is read as U). Default: bundled mature tRNAs.')
    parser.add_argument('--no-merge', action='store_true',
                        help='Keep original FASTA IDs and positions, including unassigned tRNAs. Scoring is unchanged.')
    parser.add_argument('--member-to-group', type=Path, help='JSON mapping each assigned member to its cluster')
    parser.add_argument('--group-to-members', type=Path, help='Alternative JSON mapping cluster headers to member lists')
    parser.add_argument('--merged-reference', type=Path, help='Cluster FASTA for coordinate validation')
    parser.add_argument('--position-dict', type=Path, help='JSON mapping member positions to cluster positions (1-based)')
    parser.add_argument('--chebi-mapping', type=Path, default=CHEBI)
    parser.add_argument('--q-cutoff', type=validate_cutoff,
                        help='Figure 6C only (default 0.05). Use consensus --q-score for bedRMod filtering.')
    parser.add_argument('--figure6c', action='store_true',
                        help='Also write Figure 6C fragment tracks, site overlay and omission report under phase3/')


def figure_cutoff(args):
    if args.figure6c:
        return 0.05 if args.q_cutoff is None else args.q_cutoff
    if args.q_cutoff is not None:
        raise ValueError('--q-cutoff requires --figure6c. Use consensus --q-score to filter bedRMod.')
    return None


def reference_data(args):
    fasta = args.reference_fasta or REFERENCE / 'reference.fasta'
    if args.no_merge:
        if any((args.member_to_group, args.group_to_members, args.merged_reference, args.position_dict, args.figure6c)):
            raise ValueError('--no-merge cannot be combined with cluster maps, --merged-reference or --figure6c')
        sequences = read_fasta(fasta)
        mapping = {name: name for name in sequences}
        positions = {name: range(1, len(seq) + 1) for name, seq in sequences.items()}
        return sequences, mapping, Coordinates(sequences, positions, {})

    forward = args.member_to_group
    if forward is None and args.group_to_members is None:
        forward = REFERENCE / 'member_to_group.json'
    sequences, mapping, _, _ = load_reference(fasta, forward, args.group_to_members, allow_unassigned=True)
    coordinates = load_coordinates(args.merged_reference or REFERENCE / 'merged_reference.fasta',
                                   args.position_dict or REFERENCE / 'position_dict.json',
                                   sequences, mapping, verify_terminal_cca=args.figure6c)
    return sequences, mapping, coordinates


def project(samples, stage, args, reference):
    sequences, mapping, coordinates = reference
    cutoff = figure_cutoff(args)
    if args.figure6c:
        (stage / 'phase3').mkdir()
        counts, support = defaultdict(Counter), {}
    for sample, oms in samples:
        records, _, higher = read_matches(oms, sequences, mapping, allow_unassigned=True)
        write_bedrmod(stage / f'{sample}.bedrmod', records, sequences, coordinates, args.chebi_mapping)
        if args.figure6c:
            figure_tracks(stage / 'phase3' / f'{sample}.bed', records, higher, sequences,
                          coordinates, cutoff, counts, support)
    if args.figure6c:
        phase3_sites(stage / 'phase3/tRNA_with_multimap.bed', counts, support, cutoff)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--input', action='append', required=True, type=sample_input, metavar='SAMPLE=OMS')
    parser.add_argument('--output-dir', required=True, type=Path)
    reference_arguments(parser)
    args = parser.parse_args()
    try:
        if len(args.input) != len(dict(args.input)):
            raise ValueError('Provide a unique label for each sample')
        if len({path.resolve() for _, path in args.input}) != len(args.input):
            raise ValueError('Supply each OMS input only once')
        with staged_output(args.output_dir, dict(args.input), args.figure6c) as stage:
            project(args.input, stage, args, reference_data(args))
        extra = ' and Figure 6C tracks' if args.figure6c else ''
        print(f'Wrote bedRMod{extra} for {len(args.input)} samples in {args.output_dir}')
    except (ValueError, OSError, sqlite3.Error) as exc:
        parser.exit(2, f'ERROR: {exc}\n')


if __name__ == '__main__':
    main()
