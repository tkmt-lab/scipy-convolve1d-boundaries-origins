"""Exact integer sums and finite projections for five extensions."""
import csv
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODES = ("constant", "mirror", "nearest", "reflect", "wrap")
LENGTHS = range(1, 7)


@lru_cache(None)
def labels(n):
    return tuple(f"e{i}" for i in range(n)) + ("ramp",)


@lru_cache(None)
def array(n, label, shift):
    if label == "ramp":
        return tuple(i + shift for i in range(n))
    return tuple(int(label == f"e{i}") for i in range(n))


def extension(n, p, mode):
    """Return the source index, or None for an exterior constant."""
    if 0 <= p < n:
        return p
    if mode == "constant":
        return None
    if mode == "nearest":
        return 0 if p < 0 else n - 1
    if mode == "wrap":
        return p % n
    if mode == "reflect":
        r = p % (2 * n)
        return min(r, 2 * n - 1 - r)
    if mode == "mirror":
        if n == 1:
            return 0
        r = p % (2 * n - 2)
        return min(r, 2 * n - 2 - r)
    raise ValueError(f"unknown boundary {mode}")


@lru_cache(None)
def operator(n, w, center, mode):
    """An extra column holds the affine contribution for exterior value 3."""
    rows = []
    for i in range(n):
        row = [0] * (n + 1)
        for j, weight in enumerate(w):
            source = extension(n, i + center - j, mode)
            if source is None:
                row[-1] += 3 * weight
            else:
                row[source] += weight
        rows.append(tuple(row))
    return tuple(rows)


def response(n, w, c, mode, x):
    return tuple(sum(a * b for a, b in zip(row, (*x, 1)))
                 for row in operator(n, w, c, mode))


def groups():
    for n, m in product(LENGTHS, repeat=2):
        for x_id, h_id in product(labels(n), labels(m)):
            yield n, m, x_id, h_id


def call_keys():
    for n, m, x, h in groups():
        for mode, c in product(MODES, range(m)):
            yield n, m, x, h, mode, c - m // 2


def matrix_keys():
    for n, m in product(LENGTHS, repeat=2):
        for h, c in product(labels(m), range(m)):
            yield "transpose", n, m, h, c - m // 2
        if n >= 2 and m % 2 == 1:
            for r in range(m // 2 + 1):
                yield "weighted", n, m, f"d{r}", 0


def rows(filename, columns):
    with (HERE / filename).open(encoding="ascii", newline="") as f:
        reader = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        if next(reader, []) != columns.split():
            raise ValueError(f"{filename}: unexpected header")
        for row in reader:
            if len(row) != len(columns.split()):
                raise ValueError(f"{filename}: unexpected column count")
            yield row


def number(s):
    value = int(s)
    if s != str(value):
        raise ValueError(f"noncanonical integer {s!r}")
    return value


def vector(s, length, bound):
    values = tuple(number(token) for token in s.split(","))
    if len(values) != length or any(abs(v) > bound for v in values):
        raise ValueError("vector length or value outside domain")
    return values


def load_measurements():
    calls, matrices = {}, {}
    remaining = set(call_keys())
    for n, m, x, h, mode, o, values, pairs in rows(
            "finite-calls.tsv", "n m x h mode origin api samples"):
        key = (number(n), number(m), x, h, mode, number(o))
        if key not in remaining:
            raise ValueError(f"unregistered or duplicate call {key}")
        remaining.remove(key)
        n = key[0]
        full = vector(values, n, 84)
        samples = tuple(vector(pair, 2, 84) for pair in pairs.split("/")) if pairs else ()
        coordinates = tuple(i for i, _ in samples)
        if (coordinates != tuple(sorted(set(coordinates)))
                or any(i < 0 or i >= n for i in coordinates)):
            raise ValueError(f"invalid sample coordinates for {key}")
        calls[key] = full, samples
    if remaining:
        raise ValueError("missing finite calls")
    remaining = set(matrix_keys())
    for test, n, m, h, o, lhs, rhs in rows(
            "finite-matrices.tsv", "test n m h origin lhs rhs"):
        key = test, number(n), number(m), h, number(o)
        if key not in remaining:
            raise ValueError(f"unregistered or duplicate matrix {key}")
        remaining.remove(key)
        size = key[1] ** 2
        matrices[key] = vector(lhs, size, 42), vector(rhs, size, 42)
    if remaining:
        raise ValueError("missing finite matrices")
    return calls, matrices


def compare_matrices(matrices, metrics):
    for (test, n, m, h, o), saved in matrices.items():
        center = m // 2 + o
        if test == "transpose":
            w = array(m, h, 1)
            a = operator(n, w, center, "wrap")
            rev = operator(n, w[::-1], m - 1 - center, "wrap")
            lhs = tuple(a[j][i] for i, j in product(range(n), repeat=2))
            rhs = tuple(rev[i][j] for i, j in product(range(n), repeat=2))
            metrics["transpose_pairs"] += 1
        else:
            r = int(h[1:])
            w = tuple(int(abs(t - center) == r) for t in range(m))
            a = operator(n, w, center, "mirror")
            weights = tuple(1 if i in (0, n - 1) else 2 for i in range(n))
            lhs = tuple(weights[i] * a[i][j] for i, j in product(range(n), repeat=2))
            rhs = tuple(weights[j] * a[j][i] for i, j in product(range(n), repeat=2))
            metrics["mirror_matrices"] += 1
        if lhs != rhs or (lhs, rhs) != saved:
            raise ValueError(f"matrix mismatch for {(test, n, m, h, o)}: expected {(lhs, rhs)}, saved {saved}")


def minimum_coordinates(vectors):
    """First minimum projection that distinguishes all distinct full vectors."""
    n = len(vectors[0])
    distinct = set(vectors)
    supports = {frozenset(i for i in range(n) if left[i] != right[i])
                for left, right in combinations(distinct, 2)}
    first = None
    for size in range(n + 1):
        for coords in combinations(range(n), size):
            projected = {tuple(v[i] for i in coords) for v in distinct}
            preserves = len(projected) == len(distinct)
            if preserves != all(not support.isdisjoint(coords) for support in supports):
                raise ValueError("difference supports and direct projection disagree")
            if preserves and first is None:
                first = coords
    if first is None:
        raise ValueError("full projection lost a vector")
    return first


def build():
    calls, matrices = load_measurements()
    metrics = Counter()
    compare_matrices(matrices, metrics)
    mode_stats = {pair: Counter() for pair in combinations(MODES, 2)}
    origin_stats = {mode: Counter() for mode in MODES}
    actual = {mode: set() for mode in MODES}
    for n, m, x_id, h_id in groups():
        x, h = array(n, x_id, -1), array(m, h_id, 1)
        by_mode = {}
        for mode in MODES:
            stats = origin_stats[mode]
            stats["groups"] += 1
            full = [response(n, h, c, mode, x) for c in range(m)]
            by_mode[mode] = full
            coords = minimum_coordinates(full)
            for c, v in enumerate(full):
                o = c - m // 2
                key = n, m, x_id, h_id, mode, o
                api, samples = calls[key]
                expected = tuple((i, v[i]) for i in coords)
                if tuple(i for i, _ in samples) != coords:
                    raise ValueError(f"missing or unexpected sample coordinate for {key}")
                if v != api or samples != expected:
                    raise ValueError(f"finite call {key}: expected {(v, expected)}, saved {(api, samples)}")
                actual[mode].add((x, h, o))
                metrics["finite_vectors"] += 1
                metrics["finite_coords"] += len(v)
                stats["calls"] += 1
                stats["saved_coords"] += len(samples)
                stats["empty_calls"] += not samples
            for a, b in combinations(full, 2):
                stats["pairs"] += 1
                stats["distinct" if a != b else "equal"] += 1
        for c in range(m):
            minimum_coordinates([by_mode[mode][c] for mode in MODES])
        for (a, b), counts in mode_stats.items():
            for c in range(m):
                if by_mode[a][c] != by_mode[b][c]:
                    counts["distinct"] += 1
                else:
                    counts["equal"] += 1
                    counts["equal_at_x_only"] += operator(n, h, c, a) != operator(n, h, c, b)
    mode_cols = ["mode_a", "mode_b", "distinct", "equal", "equal_at_x_only"]
    mode_rows = [mode_cols]
    for (a, b), counts in mode_stats.items():
        mode_rows.append([a, b, *(counts[col] for col in mode_cols[2:])])
        for col in ("distinct", "equal"):
            metrics["mode_" + col] += counts[col]
    metrics["mode_pairs"] = metrics["mode_distinct"] + metrics["mode_equal"]
    origin_cols = "mode groups calls actual_calls pairs distinct equal saved_coords empty_calls".split()
    origin_rows = [origin_cols]
    for mode, counts in origin_stats.items():
        counts["actual_calls"] = len(actual[mode])
        origin_rows.append([mode, *(counts[col] for col in origin_cols[1:])])
        for col in ("pairs", "distinct", "equal", "saved_coords"):
            metrics["origin_" + col] += counts[col]
    return {"mode-pairs.tsv": mode_rows, "origin-by-mode.tsv": origin_rows}, dict(metrics)
