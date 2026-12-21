"""Reconstruct the coordinates for the two version-specific regression runs."""
import csv
import re
from fractions import Fraction
from pathlib import Path

VERSIONS = ("1.17.0", "1.18.1")
MODES = ("reflect", "mirror", "nearest", "wrap", "constant")
BASIS = tuple(tuple(int(i == j) for i in range(3)) for j in range(3))
WEIGHTS = (1, 2, 1)
EPS = Fraction(1, 2**52)
FIXTURE = Path(__file__).with_name("fixed-measurements.tsv")
FIELDS = ("release", "case", "source", "role", "column", "values")
HEADER = ("target_version", "case_id", "i", "j", "status", "branch", "D", "H",
          "regression_api", "version_api")


def cases():
    """Map the labels to the published input arguments. A call key is (role, basis column)."""
    for mode in MODES:
        yield "P-sum-" + mode, {("main", ""): ((-1, 0, 1), (1, 2, 3, 4), mode, -2)}
    transpose = {}
    for j, vector in enumerate(BASIS):
        transpose["main", str(j)] = (vector, (1, 0), "wrap", 0)
        transpose["reverse", str(j)] = (vector, (0, 1), "wrap", -1)
    yield "P-transpose", transpose
    yield "P-mirror", {("main", str(j)): (x, (1, 0, 1), "mirror", 0)
                       for j, x in enumerate(BASIS)}
    for d in (51, 52, 53):
        t = Fraction(1, 2**d)
        for direction, h in (("F", (t, 0, 0)), ("R", (0, 0, t))):
            yield f"Q-{direction}{d}", {("main", ""): ((0, 2**52, 0), h, "wrap", 0)}
    yield "Q-round", {("main", ""): ((0, 2**53, 1), (0, 0, EPS), "wrap", 0)}


def classification(version, case):
    if case.startswith("P-") and version != VERSIONS[0]:
        return "excluded"
    if case == "Q-round":
        return "rounding_hold"
    return "accepted"


def registry():
    schema = {}
    for version in VERSIONS:
        for case, calls in cases():
            status = classification(version, case)
            if status == "accepted":
                for role, j in calls:
                    schema[version, case, "regression", role, j] = 3
            if status != "excluded":
                schema[version, case, "version", "comparison", ""] = 9 if len(calls) > 1 else 3
    return schema


def load_measurements():
    expected = registry()
    saved = {}
    with FIXTURE.open(encoding="ascii", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", strict=True)
        if tuple(next(rows, ())) != FIELDS:
            raise ValueError("fixed measurement columns differ")
        for row in rows:
            key = tuple(row[:-1])
            if key not in expected or key in saved:
                raise ValueError(f"unknown or repeated fixed measurement {key}")
            tokens = row[-1].split(",")
            if len(tokens) != expected[key]:
                raise ValueError(f"invalid fixed measurement dimensions {key}")
            if any(len(s) > 40 or not re.fullmatch(r"-?(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?", s)
                   for s in tokens):
                raise ValueError(f"invalid fixed measurement number {key}")
            values = [Fraction(s) for s in tokens]
            if any(str(v) != s or abs(v) > 26 for s, v in zip(tokens, values)):
                raise ValueError(f"invalid fixed measurement value {key}")
            saved[key] = values
    if saved.keys() != expected.keys():
        raise ValueError("missing fixed measurement")
    return saved


def response(x, h, mode, origin):
    from finite_tables import response as finite_response
    return finite_response(len(x), h, len(h) // 2 + origin, mode, x)


def components(case, responses):
    """Rows (i,j) of A^T and B, WA and A^TW, or a single response."""
    if case == "P-transpose":
        return [(i, j, responses["main", str(i)][j], responses["reverse", str(j)][i])
                for i in range(3) for j in range(3)]
    if case == "P-mirror":
        return [(i, j, WEIGHTS[i] * responses["main", str(j)][i],
                 WEIGHTS[j] * responses["main", str(i)][j])
                for i in range(3) for j in range(3)]
    return [(i, "", y, y) for i, y in enumerate(responses["main", ""])]


def build():
    saved = load_measurements()
    table = [HEADER]
    counts = dict(accepted_cells=0, accepted_coords=0, rounding_hold_cells=0, excluded_cells=0)
    for version in VERSIONS:
        for case, calls in cases():
            status = classification(version, case)
            # Count version-specific exclusions without introducing measurement coordinates.
            counts[status + "_cells"] += 1
            if status == "excluded":
                continue
            branch = ""
            direct = {key: response(*args) for key, args in calls.items()}
            rows = components(case, direct)
            expected_api = [right for _, _, _, right in rows]
            if case.startswith("Q-"):
                x, h, mode, origin = calls["main", ""]
                symmetric = abs(float(h[0]) - float(h[2])) <= float(EPS)
                branch = "symmetric" if symmetric else "general"
                if symmetric:
                    chosen = (h[2], h[1], h[2])
                    exact = response(x, chosen, mode, origin)
                    rows = [(i, j, left, exact[i]) for i, j, left, _ in rows]
                    # All registered Q kernels have zero central weight; round the pair sum first.
                    expected_api = [Fraction(float(h[2]) * (float(x[i - 1]) + float(x[(i + 1) % 3])))
                                    for i in range(3)]
            version_values = saved[version, case, "version", "comparison", ""]
            observed = None
            if status == "accepted":
                measured = {key: saved[(version, case, "regression", *key)] for key in calls}
                observed = components(case, measured)
                counts["accepted_coords"] += len(rows)
            for pos, (i, j, left, right) in enumerate(rows):
                if version_values[pos] != expected_api[pos]:
                    raise ValueError(f"{(version, case, i, j)}: version run {version_values[pos]}, "
                                     f"binary64 prediction {expected_api[pos]}")
                reg = ""
                if observed is not None:
                    _, _, reg_left, reg = observed[pos]
                    if reg != right or (len(calls) > 1 and reg_left != left):
                        raise ValueError(f"{(version, case, i, j)}: regression {reg}, prediction {right}; "
                                         f"matrix left side {reg_left}, prediction {left}")
                table.append(tuple(map(str, (version, case, i, j, status, branch, left, right,
                                             reg, version_values[pos]))))
    return {"fixed-coordinates.tsv": table}, counts
