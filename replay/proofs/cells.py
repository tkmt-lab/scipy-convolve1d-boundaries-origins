"""Replay the finite, versioned coordinates in fixed-calls.tsv (standard library)."""
import csv
from fractions import Fraction
from pathlib import Path
import re
import sys


EXTENSIONS = {
    '1.17.0': '241001f0eaa510a96ceaba9affed1e49c3387b8f2daaef10f986111303ee4941',
    '1.18.1': '100424b75cdc0e0d0a42ef8a9df2f205597706c3567100bfe929f246b2a33df0',
}
MODES = ('reflect', 'mirror', 'wrap', 'nearest', 'constant')
FIELDS = 'target case state role basis loaded extension mode origin x w regression diagnostic'.split()
NA = 'null'


def vec(values):
    return ','.join(str(Fraction(v)) for v in values)


def plan():
    calls = {}

    def add(case, role, basis, mode, origin, x, w):
        key = (version, case, role, str(basis))
        calls[key] = (mode, str(origin), vec(x), vec(w))

    for version in EXTENSIONS:
        for mode in MODES:
            add('P-sum-' + mode, 'main', NA, mode, -2, [-1, 0, 1], [1, 2, 3, 4])
        for j in range(3):
            x = [int(i == j) for i in range(3)]
            add('P-transpose', 'main', j, 'wrap', 0, x, [1, 0])
            add('P-transpose', 'reverse', j, 'wrap', -1, x, [0, 1])
            add('P-mirror', 'main', j, 'mirror', 0, x, [1, 0, 1])
        for d in (51, 52, 53):
            t = Fraction(1, 2**d)
            for label, h in [('F', [t, 0, 0]), ('R', [0, 0, t])]:
                add(f'Q-{label}{d}', 'main', NA, 'wrap', 0, [0, 2**52, 0], h)
        add('Q-round', 'main', NA, 'wrap', 0, [0, 2**53, 1], [0, 0, Fraction(1, 2**52)])
    omitted = {k[1] for k in calls if k[0] == '1.18.1' and k[1].startswith('P-')}
    scheduled = {k: v for k, v in calls.items() if not (k[0] == '1.18.1' and k[1] in omitted)}
    scheduled.update({('1.18.1', c, NA, NA): (NA,) * 4 for c in omitted})
    return scheduled


def parse_output(value):
    parts = value.split(',')
    if len(parts) != 3 or any(len(s) > 48 or re.fullmatch(r"-?[0-9]+(?:/[1-9][0-9]*)?", s) is None
                              for s in parts):
        raise ValueError('fixed.cells: malformed output vector')
    try:
        values = tuple(Fraction(s) for s in parts)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError('fixed.cells: malformed coordinate') from exc
    if vec(values) != value or any(abs(q) > 30 or q.denominator > 2**53 or q.denominator & (q.denominator - 1) for q in values):
        raise ValueError('fixed.cells: output outside the registered range')
    return values


def extend(x, p, mode):
    if mode == 'constant':
        return x[p] if 0 <= p < 3 else 3
    if mode == 'wrap':
        return x[p % 3]
    if mode == 'nearest':
        return x[max(0, min(2, p))]
    if mode == 'reflect':
        return x[min(p % 6, 5 - p % 6)]
    return x[min(p % 4, 4 - p % 4)]  # mirror, n=3


def predict(case, args):
    mode, o, signal, kernel = args
    x = tuple(map(Fraction, signal.split(',')))
    w = tuple(map(Fraction, kernel.split(',')))
    c = len(w) // 2 + int(o)
    exact = tuple(sum(h * extend(x, i + c - j, mode) for j, h in enumerate(w)) for i in range(3))
    if case.startswith('P-') or abs(w[0] - w[2]) > Fraction(1, 2**52):
        return exact, exact, exact
    # Three-tap end kernels, zero centre. Symmetry test precedes antisymmetry.
    selected = tuple(w[2] * (x[(i-1) % 3] + x[(i+1) % 3]) for i in range(3))
    order = tuple(Fraction(float(w[2]) * (float(x[(i-1) % 3]) + float(x[(i+1) % 3])))
                  for i in range(3))
    return exact, selected, order


def validate(root):
    scheduled = plan()
    results = {}
    with (Path(root) / 'fixed-calls.tsv').open(encoding='utf-8', newline='') as stream:
        reader = csv.reader(stream, delimiter='\t')
        if next(reader, None) != FIELDS:
            raise ValueError('fixed.cells: missing or unknown columns')
        for row in reader:
            if len(row) != len(FIELDS):
                raise ValueError('fixed.cells: incorrect row length')
            v, case, state, role, basis, loaded, ext, mode, o, x, w, reg, diag = row
            key = v, case, role, basis
            if key not in scheduled or key in results:
                raise ValueError('fixed.cells: unregistered or duplicate call')
            if (mode, o, x, w) != scheduled[key]:
                raise ValueError('fixed.cells: arguments differ from plan')
            if role == NA:
                if (state, loaded, ext, reg, diag) != ('excluded', NA, NA, NA, NA):
                    raise ValueError('fixed.cells: unexpected evidence for excluded cell')
                results[key] = None
                continue
            if (loaded, ext) != (v, EXTENSIONS[v]):
                raise ValueError('fixed.cells: missing or inconsistent runtime')
            if case == 'Q-round':
                if state != 'held' or reg != NA:
                    raise ValueError('fixed.cells: rounding diagnostic is outside regression')
                results[key] = parse_output(diag)
            else:
                if state != 'accepted' or diag != NA:
                    raise ValueError('fixed.cells: invalid acceptance fields')
                results[key] = parse_output(reg)
    if set(results) != set(scheduled):
        raise ValueError('fixed.cells: missing calls')
    return results


def check(root, results=None):
    if results is None:
        results = validate(root)
    scheduled = plan()
    sizes = {}
    for key, y in results.items():
        v, case, role, j = key
        if y is None:
            continue
        exact, selected, order = predict(case, scheduled[key])
        if y != order:
            raise ValueError(f'fixed.cells: API and order disagree at {key}')
        if case == 'Q-round':
            if selected == order:
                raise ValueError('fixed.cells: missing rounding witness')
            continue
        if selected != order:
            raise ValueError('fixed.cells: inexact accepted reference')
        sizes[v, case] = 9 if j != NA else 3
    # y[i] of column j is A[i,j]. Compare the two recorded sides by coordinate.
    v = '1.17.0'
    weight = (1, 2, 1)
    for i in range(3):
        for j in range(3):
            at = results[v, 'P-transpose', 'main', str(i)][j]
            b = results[v, 'P-transpose', 'reverse', str(j)][i]
            wa = weight[i] * results[v, 'P-mirror', 'main', str(j)][i]
            atw = weight[j] * results[v, 'P-mirror', 'main', str(i)][j]
            if at != b or wa != atw:
                raise ValueError('fixed.cells: matrix comparison failed')
    return f'fixed.cells: {len(sizes)} accepted cells, {sum(sizes.values())} coordinates'


if __name__ == '__main__':
    try:
        if len(sys.argv) > 2:
            raise ValueError('usage: cells.py [packet-directory]')
        print(check(Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).resolve().parent))
    except (OSError, ValueError, csv.Error) as exc:
        print(exc, file=sys.stderr)
        sys.exit(1)
