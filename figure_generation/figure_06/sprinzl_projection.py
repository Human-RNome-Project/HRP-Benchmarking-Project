"""Map merged-reference residues onto the Figure 6C Sprinzl workbook.

$Maintainer: Sam Wein $
$Authors: Sam Wein $
"""
from pathlib import Path


def normalize(sequence):
    return sequence.upper().replace("T", "U")


def read_reference(path):
    records = {}
    for entry in Path(path).read_text().split(">")[1:]:
        header, *lines = entry.splitlines()
        accession = header.split()[0]
        if accession in records:
            raise ValueError(f"Duplicate merged reference accession: {accession}")
        records[accession] = normalize("".join(lines))
    if not records:
        raise ValueError(f"No tRNA records in {path}")
    return records


def optimal_matches(reference, workbook, match, mismatch, gap):
    """Return possible workbook indices for each residue across all optimal alignments."""
    rows, cols = len(reference), len(workbook)

    def substitution(i, j):
        if reference[i] == workbook[j]:
            return match
        if reference[i] not in "ACGU" or workbook[j] not in "ACGU":
            return 0
        return mismatch

    # An alignment edge occurs on an optimal path if the scores before and
    # after the edge, plus the edge score, equal the global optimum.
    forward = [[0] * (cols + 1) for _ in range(rows + 1)]
    backward = [[0] * (cols + 1) for _ in range(rows + 1)]
    for i in range(rows + 1):
        forward[i][0] = i * gap
        backward[i][cols] = (rows - i) * gap
    for j in range(cols + 1):
        forward[0][j] = j * gap
        backward[rows][j] = (cols - j) * gap
    for i in range(1, rows + 1):
        for j in range(1, cols + 1):
            forward[i][j] = max(forward[i - 1][j - 1] + substitution(i - 1, j - 1),
                                forward[i - 1][j] + gap, forward[i][j - 1] + gap)
    for i in reversed(range(rows)):
        for j in reversed(range(cols)):
            backward[i][j] = max(backward[i + 1][j + 1] + substitution(i, j),
                                 backward[i + 1][j] + gap, backward[i][j + 1] + gap)
    optimum = forward[rows][cols]
    for i in range(rows):
        matches = {j for j in range(cols)
                   if forward[i][j] + substitution(i, j) + backward[i + 1][j + 1] == optimum}
        if any(forward[i][j] + gap + backward[i + 1][j] == optimum for j in range(cols + 1)):
            matches.add(None)
        yield matches


def project_sprinzl(reference, workbook, columns):
    """Keep residue order for equal-length rows and align length-discordant rows."""
    if len(reference) == len(workbook):
        return dict(enumerate(columns))
    # For rows such as SeC, keep only positions agreed upon by both scoring
    # schemes and every tied alignment under either scheme.
    first = optimal_matches(reference, workbook, match=3, mismatch=-3, gap=-4)
    second = optimal_matches(reference, workbook, match=2, mismatch=-1, gap=-3)
    result = {}
    for position, (left, right) in enumerate(zip(first, second, strict=True)):
        candidates = left | right
        if len(candidates) == 1 and None not in candidates:
            result[position] = columns[candidates.pop()]
    return result
