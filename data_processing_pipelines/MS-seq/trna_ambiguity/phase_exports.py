#!/usr/bin/env python3
"""Export tRNA mappings, merged frequencies and the RNOme Phase 2 BED.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
import argparse
import ast
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
import hashlib
import json
from pathlib import Path
import tempfile

from merged_sites import FREQUENCY_COLUMNS, frequency_rows, load_coordinates, report_sample
from trna_groups import load_reference, validate_cutoff, write_tsv

REFERENCE = Path(__file__).resolve().parent/'reference'
RENAME_SOURCE = REFERENCE.parent.parent / 'MS_consensus_creation/renaming_functions.py'
BED_CORE = 'chrom chromStart chromEnd name score strand thickStart thickEnd itemRgb coverage frequency'


def tsv(path):
    with path.open(newline='') as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def phase_label(label):
    if label in {'mA?', 'mC?', 'mG?', 'mU?'}:
        return 'mx' + label[1]
    return label


def load_labels(source):
    """Use the original RNOME consensus writer's public symbol and ID tables."""
    tables = {}
    for node in ast.walk(ast.parse(source.read_text())):
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
            if name in {'mod_to_symbol', 'mod_to_id'}:
                tables[name] = ast.literal_eval(node.value)
    if set(tables) != {'mod_to_symbol', 'mod_to_id'}:
        raise ValueError(f'RNOME modification label tables are missing in {source}')
    return tables


def rows_for_bed(path, columns, rows, metadata):
    with path.open('w', newline='') as stream:
        stream.write('#fileformat=bedRModv2\n')
        stream.write('#rnome_reference_coordinates=merged tRNA FASTA; BED sites 0-based half-open\n')
        for key, value in metadata.items():
            stream.write(f'#{key}={value}\n')
        stream.write('#' + '\t'.join(columns.split()) + '\n')
        csv.writer(stream, delimiter='\t', lineterminator='\n').writerows(rows)


def bed_site(group, pos, label, q, count, level, *, phase2=False):
    start = pos - 1
    score = 1 - q if phase2 else q
    return (group, start, pos, label, format(score, '.12g'), '+', start, pos, '0,0,0',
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


def read_evidence(report, *, include_fragments=True):
    accepted = {row['observation_id']: row for row in tsv(report/'spectrum_evidence.tsv')
                if row['accepted'] == '1'}
    covered = defaultdict(set)
    support = {}
    for row in tsv(report/'site_observations.tsv'):
        obs = row['observation_id']
        pos = int(row['merged_position'])
        # A localization tie can cover a residue without establishing whether
        # it is modified. Only the latter decision gates modification support.
        if include_fragments and supports_fragment_coverage(row['site_status']):
            covered[obs].add(pos)
        if not row['site_status'].startswith('resolved'):
            continue
        states = json.loads(row['observed_base_and_labels_json'])
        base, label = states[0]
        if label:
            # None denotes same-base modified evidence with conflicting labels.
            key = row['cluster'], pos, base, phase_label(label) if len(states) == 1 else None
            q = float(accepted[obs]['psm_q'])
            support[key] = min(q, support.get(key, q))
    fragments = defaultdict(dict)
    if not include_fragments:
        return support, fragments
    for row in tsv(report/'individual_mappings.tsv'):
        obs, group = row['observation_id'], row['cluster']
        if row['is_top'] != '1' or obs not in accepted or not group:
            continue
        evidence = accepted[obs]
        mapping_count = (len(json.loads(evidence['clusters_json']))
                         + len(json.loads(evidence['unassigned_members_json'])))
        projected = json.loads(row['usable_merged_positions_json'])
        positions = [pos for pos in projected if pos is not None
                     and (mapping_count > 1 or pos in covered[obs])]
        # Split each placement separately so overlaps between different possible
        # placements never turn into a longer claimed contiguous fragment.
        anchors = dict(zip(projected, row['reference_fragment'], strict=True))
        for left, right in contiguous(positions):
            key = group, left, right, anchors[left+1], mapping_count
            fragments[key][obs] = float(evidence['psm_q'])
    return support, fragments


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


def phase2_rows(counts, support, labels):
    seen = set()
    for (group, pos, base), state in sorted(counts.items()):
        codes = Counter()
        for label, count in state.items():
            if label:
                codes[phase_label(label)] += count
        for label, numerator in sorted(codes.items()):
            key = group, pos, label
            if key in seen:
                raise ValueError(f'Phase 2 cannot identify the member base of multiple calls: {key}')
            seen.add(key)
            total = sum(state.values())
            yield (*bed_site(group, pos, label, support[group, pos, base, label], total,
                            100*numerator/total, phase2=True),
                   labels['mod_to_symbol'].get(label) or '.', labels['mod_to_id'].get(label) or '.')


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


def write_phase2(path, counts, support, labels, cutoff, existing=None):
    rows = list(phase2_rows(counts,support,labels))
    if existing is not None:
        comments, previous = [], []
        for line in existing.read_text().splitlines():
            if line.startswith('#'):
                if not line.startswith(('#fileformat=', '#chrom')):
                    comments.append(line)
                continue
            if not line.strip():
                continue
            fields = line.split('\t')
            if len(fields)!=13:
                raise ValueError(f'Expected an existing 13-column Phase 2 BED: {existing}')
            if not fields[0].startswith('hs_tRNA'):
                previous.append(line)
        # Keep the existing other-biotype records and header, including any
        # chemistry definitions. The score annotation below applies to nuclear tRNA.
        with path.open('w', newline='') as stream:
            stream.write('#fileformat=bedRModv2\n')
            stream.writelines(line+'\n' for line in comments)
            stream.write(f'#rnome_nuclear_tRNA_score=1 - minimum supporting PSM q-value; q <= {cutoff}\n')
            stream.write('#'+BED_CORE+' single_letter_code mod_id\n')
            stream.writelines(line+'\n' for line in previous)
            csv.writer(stream,delimiter='\t',lineterminator='\n').writerows(rows)
    else:
        rows_for_bed(path, BED_CORE+' single_letter_code mod_id', rows, {
            'rnome_nuclear_tRNA_score': '1 - minimum supporting PSM q-value; higher is better',
            'coverage': 'eligible spectra for the same cluster, position and member base',
            'frequency': '100 times the fraction carrying this reported modification label',
            'psm_q_cutoff': cutoff})


def export_phases(reports, frequencies, output, coordinates, handler, cutoff, existing=None, *, figure6c=False):
    phase2, phase3 = output/'phase2', output/'phase3'
    phase2.mkdir()
    if figure6c:
        phase3.mkdir()
    all_support = {}
    all_counts = defaultdict(Counter)
    for sample, report in reports.items():
        support, fragments = read_evidence(report, include_fragments=figure6c)
        for key, q in support.items():
            all_support[key] = min(q, all_support.get(key,q))
        for key, state in frequencies[sample].items():
            all_counts[key].update(state)
        if figure6c:
            phase3_fragments(phase3/f'{sample}.bed',fragments,cutoff)
    labels = load_labels(handler)
    write_phase2(phase2/'MS_tRNA.bed', all_counts, all_support, labels, cutoff)
    if existing is not None:
        write_phase2(phase2/'MS_rRNA_tRNA.bed', all_counts, all_support, labels, cutoff, existing)
    if figure6c:
        phase3_sites(phase3/'tRNA_with_multimap.bed', all_counts, all_support, cutoff)
    write_tsv(output/'merged_site_frequencies_pooled.tsv', FREQUENCY_COLUMNS,
              frequency_rows('all_recordings',all_counts,coordinates))


@contextmanager
def staged_output(output):
    existing = output.exists()
    if existing and (not output.is_dir() or any(output.iterdir())):
        raise ValueError(f'Projection output must be a new or empty directory: {output}')
    output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.trna-project-', dir=output if existing else output.parent) as temp:
        stage = Path(temp)/'results'
        stage.mkdir()
        yield stage
        if not existing:
            stage.rename(output)
        else:
            # The output may be a container mount point. Publish the completion
            # manifest after moving the reports into that mounted directory.
            for path in sorted(stage.iterdir(),key=lambda p:p.name=='projection_manifest.json'):
                path.rename(output/path.name)


def valid_sample(sample):
    return (bool(sample) and Path(sample).name == sample
            and sample not in {'.','..','tRNA_with_multimap'} and not any(c in sample for c in '\t\n\r'))


def sample_input(value):
    sample, separator, path = value.partition('=')
    if not separator or not valid_sample(sample) or not path:
        raise argparse.ArgumentTypeError('Expected SAMPLE=path/to/search.oms with a plain sample identifier')
    return sample, Path(path)


def reference_arguments(parser):
    parser.add_argument('--reference-fasta', type=Path, default=REFERENCE/'reference.fasta')
    parser.add_argument('--member-to-group', type=Path, default=REFERENCE/'member_to_group.json')
    parser.add_argument('--group-to-members', type=Path)
    parser.add_argument('--merged-reference', type=Path, default=REFERENCE/'merged_reference.fasta')
    parser.add_argument('--position-dict', type=Path, default=REFERENCE/'position_dict.json')
    parser.add_argument('--bed-labels-source', type=Path, default=RENAME_SOURCE)
    parser.add_argument('--phase2-ms-bed', type=Path, help='Replace nuclear tRNA in an existing combined Phase 2 MS BED')
    parser.add_argument('--figure6c', action='store_true',
                        help='Also write Figure 6C fragment tracks, site overlay and omission report under phase3/')


def project(samples, output, args):
    if not samples or any(not valid_sample(sample) for sample, _ in samples):
        raise ValueError('Provide at least one valid sample label without path separators or the reserved overlay name')
    if len(samples) != len(dict(samples)):
        raise ValueError('Provide a unique label for each sample')
    oms_files = [path.resolve() for _, path in samples]
    if len(set(oms_files)) != len(oms_files):
        raise ValueError('Each OMS input can contribute to the pooled report once')
    reverse = args.group_to_members
    if reverse is None and args.member_to_group == REFERENCE/'member_to_group.json':
        reverse = REFERENCE/'group_to_members.json'
    sequences,mapping,_,_ = load_reference(args.reference_fasta,args.member_to_group,reverse,allow_unassigned=True)
    coordinates = load_coordinates(args.merged_reference,args.position_dict,sequences,mapping,verify_terminal_cca=True)
    with staged_output(output) as stage:
        reports, frequencies, summary = {}, {}, {}
        for sample, oms in samples:
            reports[sample] = stage/'samples'/sample
            summary[sample], frequencies[sample] = report_sample(
                oms.parent,sample,sequences,mapping,coordinates,args.q_cutoff,oms=oms,report_dir=reports[sample])
        export_phases(reports,frequencies,stage,coordinates,args.bed_labels_source,args.q_cutoff,
                      args.phase2_ms_bed,figure6c=args.figure6c)
        write_tsv(stage/'unassigned_members.tsv', ('member','sequence'), [
            dict(member=member,sequence=sequences[member]) for member in sorted(sequences.keys()-mapping.keys())])
        write_tsv(stage/'uncertain_cca_projections.tsv', ('member','cluster','member_position','supplied_merged_position'), [
            dict(member=member,cluster=mapping[member],member_position=i+1,
                 supplied_merged_position=coordinates.positions[member][i])
            for member, indices in sorted(coordinates.uncertain.items()) for i in sorted(indices)])
        inputs = [args.reference_fasta,args.member_to_group,args.merged_reference,args.position_dict,
                  args.bed_labels_source,reverse,args.phase2_ms_bed,*oms_files]
        (stage/'projection_manifest.json').write_text(json.dumps({
            'q_cutoff':args.q_cutoff,'members':len(sequences),'unassigned_members':len(sequences)-len(mapping),
            'clusters':len(coordinates.merged),'figure6c':args.figure6c,'summary':summary,
            'input_sha256':{str(path):sha(path) for path in inputs if path is not None},
            'output_sha256':{str(path.relative_to(stage)):sha(path) for path in sorted(stage.rglob('*')) if path.is_file()}
        }, indent=2)+'\n')
    extra = ' and Figure 6C tracks' if args.figure6c else ''
    print(f'Wrote Phase 2 and mapping reports{extra} for {len(samples)} samples in {output}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', action='append', required=True, type=sample_input, metavar='SAMPLE=OMS')
    parser.add_argument('--output-dir', required=True, type=Path)
    parser.add_argument('--q-cutoff', type=validate_cutoff, default=0.05)
    reference_arguments(parser)
    args = parser.parse_args()
    try:
        project(args.input,args.output_dir,args)
    except (ValueError, OSError) as exc:
        parser.exit(2, f'ERROR: {exc}\n')


if __name__ == '__main__':
    main()
