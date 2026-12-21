"""Exact wrap sums, ordered binary64 operations and archived basis responses."""
import csv
from fractions import Fraction as Q


EPS = 2.0 ** -52
FIELDS = ("version", "case", "side", "column", "origin", "cval", "axis", "mode",
          "dtype", "x", "w", "D", "H", "ordered", "api")


def packed(values):
    return ",".join(str(Q(v)) for v in values)


def require(equal, message):
    if not equal:
        raise ValueError(message)


def select(w):
    """Select one branch for the whole kernel in public argument order."""
    s = len(w) // 2
    if len(w) % 2 == 0:
        return "general", w
    pairs = [(float(w[s-u]), float(w[s+u])) for u in range(1, s+1)]
    if all(abs(left - right) <= EPS for left, right in pairs):
        branch, sign = "symmetric", 1
    elif all(abs(left + right) <= EPS for left, right in pairs):
        branch, sign = "antisymmetric", -1
    else:
        return "general", w
    return branch, [sign * w[-1-j] for j in range(s)] + list(w[s:])


def exact(x, w, o):
    c = len(w) // 2 + o
    return [sum(w[j] * x[(i+c-j) % len(x)] for j in range(len(w))) for i in range(len(x))]


def ordered(x, w, o, branch):
    s = len(w) // 2
    values = []
    for i in range(len(x)):
        sample = [float(x[(i+s+o-j) % len(x)]) for j in range(len(w))]
        if branch == "general":
            total = float(w[0]) * sample[0]
            for j in range(len(w)-1, 0, -1):
                total += float(w[j]) * sample[j]
        else:
            total = float(w[s]) * sample[s]
            for u in range(s, 0, -1):
                a, b = sample[s+u], sample[s-u]
                pair = a + b if branch == "symmetric" else a - b
                total += pair * float(w[s+u])
        values.append(total)
    return values


def basis(k, n=3):
    return [int(i == k) for i in range(n)]


def plan():
    cases = [("even-correct", [1, 0], 0, -1), ("even-wrong", [1, 0], 0, 0),
             ("odd-correct", [1, 0, 0], 1, -1), ("odd-wrong", [1, 0, 0], 1, 1)]
    calls = {}
    for d in (51, 52, 53):
        h = Q(1, 2**d)
        for side, w in (("left", [h, 0, 0]), ("right", [0, 0, h])):
            case = f"d{d}-{side}"
            cases.append((case, w, 0, 0))
            for version in ("1.17.0", "1.18.1"):
                calls[version, case, "scaled", "1"] = ([0, 2**52, 0], w, 0, 3)
    for case, w, o, rev in cases:
        for side, kernel, origin in (("forward", w, o), ("reverse", w[::-1], rev)):
            for k in range(3):
                calls["1.17.0", case, side, str(k)] = (basis(k), kernel, origin, 0)
    return calls


def validate(root):
    calls = plan()
    data = {}
    # Validate the complete input grid, field domains and dimensions first.
    alphabet = {"0", "1", "2", "1/2"} | {str(Q(1, 2**d)) for d in (51, 52, 53)}
    with (root / "transpose.tsv").open(newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        require(tuple(next(rows, ())) == FIELDS, "transpose header")
        for row in rows:
            key = tuple(row[:4])
            require(len(row) == len(FIELDS) and key in calls and key not in data,
                    f"transpose unexpected/duplicate key or width {key}")
            x, w, o, cval = calls[key]
            require(row[4:11] == [str(o), str(cval), "0", "wrap", "float64", packed(x), packed(w)],
                    f"transpose arguments {key}")
            for field in row[11:]:
                values = field.split(",")
                require(len(values) == 3 and all(v in alphabet for v in values),
                        f"transpose output domain {key}")
            data[key] = row[11:]
    require(data.keys() == calls.keys(), "transpose missing rows")

    return data


def check(root, data=None):
    if data is None:
        data = validate(root)
    calls = plan()
    for key, (x, w, o, cval) in calls.items():
        branch, effective = select(w)
        original = packed(exact(x, w, o))
        selected = packed(exact(x, effective, o))
        predicted = packed(ordered(x, w, o, branch))
        require(data[key] == [original, selected, predicted, predicted],
                f"transpose four-way values {key}")

    for name in {key[1] for key in calls}:
        # One matrix is transposed here. Data are stored as calls (columns).
        count = [0, 0]
        for i in range(3):
            for j in range(3):
                forward = data["1.17.0", name, "forward", str(i)]
                reverse = data["1.17.0", name, "reverse", str(j)]
                for k, field in enumerate((0, 3)):
                    count[k] += forward[field].split(",")[j] != reverse[field].split(",")[i]
        wrong = name.endswith("wrong")
        selected_side = name.startswith(("d52-", "d53-"))
        require(count == [6 * wrong, 6 * (wrong or selected_side)], f"transpose matrix {name}")

    # m>n, even m: taps 0 and 2, and 1 and 3, land in the same columns.
    for k, expected in enumerate(([4, 6], [6, 4])):
        require(exact(basis(k, 2), [1, 2, 3, 4], 0) == expected, "transpose collisions")
        require(exact(basis(k, 2), [4, 3, 2, 1], -1) == expected, "even reverse origin")
    # Attacks on branch priority, comparison rounding, all-pair quantifier, center.
    h = Q(1, 2**52)
    require(select([-h/2, 0, h/2]) == ("symmetric", [h/2, 0, h/2]), "branch priority")
    require(select([-Q(1, 2**106), 0, h])[0] == "symmetric", "rounded comparison")
    require(select([1, 0, 0, h, -1])[0] == "antisymmetric", "all pairs")
    require(select([1, 2, -1, 0, -1])[0] == "general", "mixed pairs")
    branch, chosen = select([1, 3, -1])
    require(branch == "antisymmetric" and chosen == [1, 3, -1]
            and ordered([1, 0, 0], chosen, 0, branch) == [3, -1, 1], "nonzero center")
    for w, y in (([h, 0, 0], 0), ([0, 0, h], 2*h)):
        branch, eff = select(w)
        require(exact([1], w, 0) == [h] and exact([1], eff, 0) == [y]
                and ordered([1], w, 0, branch) == [y], "length-one basis")
    # General branch adds the last product before the center product.
    w = [2**53, 1, 2 - 2**53]
    x = [1, 1, 1]
    branch, _ = select(w)
    require(branch == "general" and exact(x, w, 0) == [3]*3
            and ordered(x, w, 0, branch) == [3.0]*3
            and (float(w[0]) + w[1]) + w[2] == 2.0, "general addition order")
    return f"wrap.transpose / kernel.branch: {len(calls)} calls, {3*len(calls)} coordinates"
