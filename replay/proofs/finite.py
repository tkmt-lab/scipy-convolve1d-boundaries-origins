"""Integer sums, basis matrices and projected candidate sets for finite signals."""
import csv
from itertools import combinations
from pathlib import Path

MODES = ("constant", "mirror", "nearest", "reflect", "wrap")
# n, m, centre, signal label, kernel label. Each input is called with all five modes.
PROBES = (
    (1, 1, 0, "e0", "e0"),
    (3, 2, 0, "r", "e1"),
    (5, 2, 1, "r", "e0"),
    (5, 2, 1, "e4", "e0"),
    (3, 4, 0, "e2", "e3"),
    (4, 2, 0, "e0", "e0"),
    (4, 2, 1, "e0", "e0"),
    *((3, 4, c, "e0", "e0") for c in range(4)),
)
FIELDS = ("n", "m", "center", "signal", "kernel", "mode", "scipy", "numpy",
          "axis", "cval", "dtype", "origin", "values")


def sequence(length, label, *, kernel=False):
    if label == "r":
        return tuple(i + (1 if kernel else -1) for i in range(length))
    return tuple(int(i == int(label[1:])) for i in range(length))


def extend(x, p, mode, cval):
    n = len(x)
    if 0 <= p < n:
        return x[p]
    if mode == "constant":
        return cval
    if mode == "nearest":
        return x[max(0, min(n - 1, p))]
    if mode == "wrap":
        return x[p % n]
    if mode == "reflect":
        r = p % (2 * n)
        return x[min(r, 2 * n - 1 - r)]
    if mode == "mirror":
        if n == 1:
            return x[0]
        period = 2 * (n - 1)
        r = p % period
        return x[min(r, period - r)]
    raise ValueError(f"unknown extension {mode!r}")


def convolve(x, w, c, mode, cval=3):
    return tuple(sum(v * extend(x, i + c - t, mode, cval) for t, v in enumerate(w))
                 for i in range(len(x)))


def read_observations(root):
    keys = {(str(n), str(m), str(c), x, w, a): (n, m, c, x, w, a)
            for n, m, c, x, w in PROBES for a in MODES}
    observations = {}
    with (root / "finite-calls.tsv").open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        if tuple(next(reader, [])) != FIELDS:
            raise ValueError("finite-calls.tsv: invalid header")
        for row in reader:
            if len(row) != len(FIELDS) or tuple(row[:6]) not in keys:
                raise ValueError("finite-calls.tsv: invalid key or field count")
            key = keys[tuple(row[:6])]
            n, m, c, x, w, a = key
            if key in observations:
                raise ValueError(f"duplicate observation {key}")
            if row[6:12] != ["1.17.0", "2.3.5", "0", "3", "float64", str(c - m // 2)]:
                raise ValueError(f"invalid call signature {key}")
            tokens = row[12].split(",")
            if len(tokens) != n:
                raise ValueError(f"invalid vector length {key}")
            values = tuple(map(int, tokens))
            bound = sum(sequence(m, w, kernel=True)) * max(3, n-2)
            if any(str(v) != t or abs(v) > bound for t, v in zip(tokens, values)):
                raise ValueError(f"invalid sample {key}")
            observations[key] = values
    if set(observations) != set(keys.values()):
        raise ValueError("finite-calls.tsv: missing observations")
    return observations


def basis_matrix(n, w, c):
    cols = [convolve(sequence(n, f"e{j}"), w, c, "mirror") for j in range(n)]
    return tuple(zip(*cols))


def weighted_symmetric(matrix):
    n = len(matrix)
    weight = tuple(1 if i in (0, n - 1) else 2 for i in range(n))
    return all(weight[i] * matrix[i][j] == weight[j] * matrix[j][i]
               for i in range(n) for j in range(n))


def projection_summary(vectors):
    n = len(vectors[0])
    masks = [sum(1 << i for i in range(n) if a[i] != b[i])
             for a, b in combinations(vectors, 2)]
    different = tuple(mask for mask in masks if mask)
    # Search by size and lexicographic order, before consulting the true candidate.
    for size in range(n + 1):
        for coords in combinations(range(n), size):
            mask = sum(1 << i for i in coords)
            if all(mask & d for d in different):
                return len(masks), len(different), size
    raise ValueError("full coordinates failed to separate distinct vectors")


def census():
    calls = coords = mode_pairs = mode_different = origin_pairs = origin_different = saved = 0
    for n in range(1, 7):
        for m in range(1, 7):
            for x in [sequence(n, f"e{j}") for j in range(n)] + [sequence(n, "r")]:
                kernels = [sequence(m, f"e{j}") for j in range(m)] + [sequence(m, "r", kernel=True)]
                for w in kernels:
                    rows = [[convolve(x, w, c, a) for a in MODES] for c in range(m)]
                    for by_mode in rows:
                        calls += len(by_mode)
                        coords += n * len(by_mode)
                        pairs, distinct, _ = projection_summary(by_mode)
                        mode_pairs += pairs
                        mode_different += distinct
                    for by_origin in zip(*rows):
                        pairs, distinct, size = projection_summary(by_origin)
                        origin_pairs += pairs
                        origin_different += distinct
                        saved += m * size
    return calls, coords, mode_pairs, mode_different, origin_pairs, origin_different, saved


def equal(label, actual, expected):
    if actual != expected:
        raise ValueError(f"{label}: {actual!r} differs from {expected!r}")


def check(root, observations=None):
    if observations is None:
        observations = read_observations(Path(root))
    for (n, m, c, x, w, a), values in observations.items():
        values_by_sum = convolve(sequence(n, x), sequence(m, w, kernel=True), c, a)
        equal("finite.sum " + str((n, m, c, x, w, a)), values_by_sum, values)
    equal("constant on zero input", convolve((0, 0), (0, 1), 0, "constant"), (3, 0))
    equal("mirror singleton", basis_matrix(1, (1, 0, 1), 1), ((2,),))
    equal("mirror two endpoints", basis_matrix(2, (1, 0, 1), 1), ((0, 2), (2, 0)))
    equal("mirror three points", basis_matrix(3, (1, 0, 1), 1), ((0, 2, 0), (1, 0, 1), (0, 2, 0)))
    equal("asymmetric kernel", weighted_symmetric(basis_matrix(3, (1, 0, 0), 1)), False)
    equal("shifted centre", weighted_symmetric(basis_matrix(3, (0, 1, 0), 2)), False)
    matrices = entries = 0
    for n in range(2, 7):
        for m in (1, 3, 5):
            for d in range(m // 2 + 1):
                w = tuple(int(abs(i - m // 2) == d) for i in range(m))
                equal("mirror.weight", weighted_symmetric(basis_matrix(n, w, m // 2)), True)
                matrices += 1
                entries += n * n
    equal("mirror census", (matrices, entries), (30, 540))
    # Report both the mathematical candidates on arrived coordinates and completeness.
    def compatible(rows, arrived):
        return {a for a, y in rows.items() if all(y[i] == v for i, v in arrived.items())}

    # With a single planned sample, losing it removes every distinction.
    short_modes = {a: convolve((1,), (0, 1), 0, a) for a in MODES}
    short_origins = {o: convolve((1,), (1, 0), o + 1, "constant") for o in (-1, 0)}
    equal("short mode complete", compatible(short_modes, {0: 3}), {"constant"})
    equal("short mode empty", compatible(short_modes, {}), set(MODES))
    equal("short origin complete", compatible(short_origins, {0: 1}), {-1})
    equal("short origin empty", compatible(short_origins, {}), {-1, 0})

    modes = {a: observations[3, 4, 0, "e2", "e3", a] for a in MODES}
    equal("mode complete", compatible(modes, {0: 0, 1: 0, 2: 0}), {"nearest"})
    equal("mode missing 0", compatible(modes, {1: 0, 2: 0}), {"nearest", "reflect"})
    origins = {o: observations[4, 2, o+1, "e0", "e0", "nearest"] for o in (-1, 0)}
    equal("origin missing 2", compatible(origins, {0: 1}), {-1})
    equal("origin missing 0", compatible(origins, {2: 0}), {-1, 0})
    equal("origin complete", compatible(origins, {0: 1, 2: 0}), {-1})
    equal("census", census(), (15120, 62720, 30240, 19008, 28350, 24112, 30385))
    return len(observations)
