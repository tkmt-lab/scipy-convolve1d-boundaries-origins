"""Replay the boundary examples of the nine claims in one table.

Without arguments the script recomputes every quantity of boundary.tsv with
exact rationals and the binary64 operation order of the fixed SciPy source,
and reads the archived API values from transpose.tsv, arithmetic.tsv and
fixed-calls.tsv.  ``--emit`` prints the table, ``--live`` calls the installed
SciPy on the same arguments and compares each return with the predicted order.
"""
import csv
import math
import re
import sys
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

import arithmetic
import cells
import transpose

EPS = 2.0 ** -52
H = 2.0 ** -53
M = 2.0 ** 53
FIELDS = ("claim", "case", "quantity", "value")
CLAIMS = ("finite.sum", "wrap.transpose", "mirror.weight", "kernel.branch",
          "periodic.alias", "periodic.sign", "mode.projection",
          "origin.projection", "fixed.cells")
MODES = ("constant", "mirror", "nearest", "reflect", "wrap")
VALUE = re.compile(r"[0-9A-Za-z/,.+\-_:;=() ]{1,240}")
UNMEASURED = "unmeasured"


def fail(message):
    raise ValueError(message)


def text(values):
    return ",".join(str(Q(v)) for v in values)


def matrix_text(rows):
    return "/".join(text(row) for row in rows)


def hexa(value):
    if math.isnan(value):
        return "NaN"
    if math.isinf(value):
        return "+inf" if value > 0 else "-inf"
    return float(value).hex()


# ---------------------------------------------------------------- definitions
def extend(x, p, mode, v):
    n = len(x)
    if mode == "wrap":
        return x[p % n]
    if mode == "nearest":
        return x[min(n - 1, max(0, p))]
    if mode == "reflect":
        r = p % (2 * n)
        return x[min(r, 2 * n - 1 - r)]
    if mode == "mirror":
        if n == 1:
            return x[0]
        period = 2 * (n - 1)
        r = p % period
        return x[min(r, period - r)]
    if mode == "constant":
        return x[p] if 0 <= p < n else v
    fail(f"unknown mode {mode}")


def define(x, w, c, mode="wrap", v=0):
    """D_i = sum_j w_j E(x, i+c-j) with exact rationals."""
    if not 0 <= c < len(w):
        fail("illegal center")
    return [sum(Q(w[j]) * Q(extend(x, i + c - j, mode, v)) for j in range(len(w)))
            for i in range(len(x))]


def columns(n, w, c, mode="wrap"):
    """Matrix of the definition (rows are outputs, columns are unit inputs)."""
    cols = [define([int(i == k) for i in range(n)], w, c, mode) for k in range(n)]
    return [[cols[k][i] for k in range(n)] for i in range(n)]


def transposed(a):
    return [list(row) for row in zip(*a)]


def reverse_origin(m, o):
    return m - 1 - 2 * (m // 2) - o


# ---------------------------------------------- branch and binary64 operation order
def branch(w):
    """Kernel-wide branch of the fixed C source: a test fails only if fabs(..) > EPS."""
    w = [float(v) for v in w]
    m = len(w)
    if m % 2 == 0:
        return "general"
    s = m // 2
    if not any(abs(w[s - u] - w[s + u]) > EPS for u in range(1, s + 1)):
        return "symmetric"
    if not any(abs(w[s - u] + w[s + u]) > EPS for u in range(1, s + 1)):
        return "antisymmetric"
    return "general"


def table_branch(w):
    """Same rule stated with '<= EPS' as in the reader table (finite kernels only)."""
    w = [float(v) for v in w]
    s = len(w) // 2
    if len(w) % 2 == 0:
        return "general"
    if all(abs(w[s - u] - w[s + u]) <= EPS for u in range(1, s + 1)):
        return "symmetric"
    if all(abs(w[s - u] + w[s + u]) <= EPS for u in range(1, s + 1)):
        return "antisymmetric"
    return "general"


def effective(w):
    kind = branch(w)
    s = len(w) // 2
    if kind == "general":
        return kind, list(w)
    sign = 1 if kind == "symmetric" else -1
    return kind, [sign * w[len(w) - 1 - j] for j in range(s)] + list(w[s:])


def ordered(x, w, o):
    """binary64 evaluation in the order of the fixed C loop (wrap)."""
    kind = branch(w)
    n, m = len(x), len(w)
    s = m // 2
    out = []
    for i in range(n):
        t = [float(x[(i + s + o - j) % n]) for j in range(m)]
        f = [float(v) for v in w]
        if kind == "general":
            y = f[0] * t[0]
            for j in range(m - 1, 0, -1):
                y = y + f[j] * t[j]
        else:
            y = f[s] * t[s]
            for d in range(s, 0, -1):
                pair = t[s + d] + t[s - d] if kind == "symmetric" else t[s + d] - t[s - d]
                y = y + pair * f[s + d]
        out.append(y)
    return out


def public_order(x, w, o, i):
    """Taps added in public order 0..m-1, used only as a contrast."""
    s = len(w) // 2
    y = 0.0
    for j in range(len(w)):
        y = y + float(w[j]) * float(x[(i + s + o - j) % len(x)])
    return y


def inexact_steps(x, w, o, i):
    """Count rounded pair sums, products and partial sums on the symmetric path."""
    s = len(w) // 2
    n = len(x)
    t = [Q(x[(i + s + o - j) % n]) for j in range(len(w))]
    y_f = float(w[s]) * float(t[s])
    count = int(Q(y_f) != Q(w[s]) * t[s])
    for d in range(s, 0, -1):
        pair = float(t[s + d]) + float(t[s - d])
        count += Q(pair) != t[s + d] + t[s - d]
        product_f = pair * float(w[s + d])
        count += Q(product_f) != Q(pair) * Q(w[s + d])
        total = y_f + product_f
        count += Q(total) != Q(y_f) + Q(product_f)
        y_f = total
    return count


# ---------------------------------------------------------------- the examples
def unit_matrix_from_calls(call, n, w, o):
    cols = [call([int(i == k) for i in range(n)], w, o) for k in range(n)]
    return [[cols[k][i] for k in range(n)] for i in range(n)]


def mismatches(a, b):
    """Count entries where a^T and b differ (NaN compared as a class)."""
    count = 0
    for i in range(len(a)):
        for j in range(len(a)):
            u, v = a[j][i], b[i][j]
            same = (u != u and v != v) or u == v
            count += not same
    return f"{count}/{len(a) ** 2}"


def saved_unit_matrix(data, version, case, side):
    cols = []
    for k in range(3):
        key = (version, case, side, str(k))
        if key not in data:
            return None
        cols.append([Q(v) for v in data[key][3].split(",")])
    return [[cols[k][i] for k in range(3)] for i in range(3)]


def finite_sum(add):
    add("constant-short", "D x=(0) w=(0,1) c=0 v=3", text(define([0], [0, 1], 0, "constant", 3)))
    add("constant-short", "D x=(0,0) w=(0,1) c=0 v=3", text(define([0, 0], [0, 1], 0, "constant", 3)))
    zero = define([0, 0], [0, 1], 0, "constant", 3)
    linear = [[define([int(i == k) for i in range(2)], [0, 1], 0, "constant", 3)[r] - zero[r]
               for k in range(2)] for r in range(2)]
    add("constant-short", "linear part D(e_k)-D(0)", matrix_text(linear))
    for mode in ("reflect", "mirror"):
        add("reflect-mirror", f"D_0 {mode} x=(-1,0,1) w=(0,1) c=0",
            text(define([-1, 0, 1], [0, 1], 0, mode)[:1]))
    add("mirror-n1", "D x=(5) w=(1,2,4) c=1 mirror", text(define([5], [1, 2, 4], 1, "mirror")))


def wrap_transpose(add, data):
    count = 0
    for n, m in product(range(1, 6), range(1, 7)):
        w = [Q(2 * j + 3, j + 2) * (-1) ** j for j in range(m)]
        for c in range(m):
            o = c - m // 2
            if reverse_origin(m, o) != (m - 1 - c) - m // 2:
                fail("reverse origin formula")
            if transposed(columns(n, w, c)) != columns(n, w[::-1], m - 1 - c):
                fail(f"transpose theorem n={n} m={m} c={c}")
            count += 1
    add("all-real-kernels", "matrices n<=5 m<=6 all centers", str(count))
    add("odd-even-origin", "o' for m=3 o=1 / m=2 o=0", f"{reverse_origin(3, 1)};{reverse_origin(2, 0)}")
    add("even-origin", "A(w,o=0)^T w=(1,0) n=2", matrix_text(transposed(columns(2, [1, 0], 1))))
    add("even-origin", "A(rev,o'=-1)", matrix_text(columns(2, [0, 1], 0)))
    add("even-origin", "A(rev,o'=0) wrong", matrix_text(columns(2, [0, 1], 1)))
    add("collision", "columns n=2 w=(1,2,3,4) o=0", matrix_text(transposed(columns(2, [1, 2, 3, 4], 2))))
    add("collision", "columns rev o'=-1", matrix_text(transposed(columns(2, [4, 3, 2, 1], 1))))
    for d in (51, 52, 53):
        h = Q(1, 2 ** d)
        f, r = [h, 0, 0], [0, 0, h]
        exact = (columns(3, f, 1), columns(3, r, 1))
        model = (unit_matrix_from_calls(ordered, 3, f, 0), unit_matrix_from_calls(ordered, 3, r, 0))
        case = f"one-sided-d{d}"
        add(case, "definition F^T vs R", mismatches(*exact))
        add(case, "order model F^T vs R", mismatches(*model))
        add(case, "order model R^T vs F", mismatches(model[1], model[0]))
        for version in ("1.17.0", "1.18.1"):
            saved = (saved_unit_matrix(data, version, f"d{d}-left", "forward"),
                     saved_unit_matrix(data, version, f"d{d}-left", "reverse"))
            back = (saved_unit_matrix(data, version, f"d{d}-right", "forward"),
                    saved_unit_matrix(data, version, f"d{d}-right", "reverse"))
            for label, pair in (("F^T vs R", saved), ("R^T vs F", back)):
                value = UNMEASURED if None in pair else mismatches(*pair)
                add(case, f"saved {version} {label}", value)
    h = Q(1, 2 ** 52)
    for name, w in (("F", [h, 0, 0]), ("R", [0, 0, h])):
        kind, eff = effective(w)
        add("length-one", f"{name} D/S/order", f"{text(define([1], w, 1))};{text(define([1], eff, 1))};"
            f"{hexa(ordered([1], w, 0)[0])}")


def mirror_weight(add):
    count = 0
    for n, s in product(range(2, 7), range(0, 3)):
        w = [Q(1 + min(j, 2 * s - j), 3) for j in range(2 * s + 1)]
        a = columns(n, w, s, "mirror")
        weight = [1] + [2] * (n - 2) + [1]
        for i, j in product(range(n), repeat=2):
            if weight[i] * a[i][j] != weight[j] * a[j][i]:
                fail(f"mirror weight n={n} s={s}")
        count += 1
    add("symmetric-kernels", "matrices n=2..6 m=1,3,5 WA=A^TW", str(count))
    add("n1", "A for w=(1,2,4) c=1", matrix_text(columns(1, [1, 2, 4], 1, "mirror")))
    add("n2", "A for w=(1,0,1) c=1", matrix_text(columns(2, [1, 0, 1], 1, "mirror")))
    for name, w, c in (("n3-symmetric", [1, 0, 1], 1), ("n3-one-sided", [1, 0, 0], 1),
                       ("n3-off-center", [0, 1, 0], 2)):
        a = columns(3, w, c, "mirror")
        weight = (1, 2, 1)
        add(name, "A01;A10;(WA)01;(WA)10",
            f"{a[0][1]};{a[1][0]};{weight[0] * a[0][1]};{weight[1] * a[1][0]}")


def kernel_branch(add):
    e = EPS
    cases = (
        ("priority", (-e / 2, 0.0, e / 2)),
        ("rounded-difference", (-2.0 ** -106, 0.0, e)),
        ("half-way-difference", (e, 0.0, -2.0 ** -105)),
        ("equality-d52", (2.0 ** -52, 0.0, 0.0)),
        ("outside-d51", (2.0 ** -51, 0.0, 0.0)),
        ("antisymmetric-center", (1.0, 3.0, -1.0)),
        ("general-order", (M, 1.0, 2.0 - M)),
    )
    for name, w in cases:
        add(name, "branch", branch(w))
        if branch(w) != table_branch(w):
            fail(f"finite kernel {name}: table and source rules differ")
    exact_difference = Q(-2.0 ** -106) - Q(e)
    add("rounded-difference", "exact |L-R| > eps;rounded |L-R|",
        f"{abs(exact_difference) > Q(e)};{hexa(abs(-2.0 ** -106 - e))}")
    add("antisymmetric-center", "order x=e0 o=0", ",".join(hexa(v) for v in ordered([1, 0, 0], [1, 3, -1], 0)))
    x, w = [1, 1, 1], [M, 1.0, 2.0 - M]
    add("general-order", "D;public order;source order",
        f"{text(define(x, w, 1)[:1])};{hexa(public_order(x, w, 0, 0))};{hexa(ordered(x, w, 0)[0])}")
    x, w = [M, 1, M], [1, -1, 1]
    add("pair-rounding", "D_0;S_0;order_0",
        f"{text(define(x, w, 1)[:1])};{text(define(x, effective(w)[1], 1)[:1])};{hexa(ordered(x, w, 0)[0])}")
    nan_kernel = (math.nan, 0.0, 1.0)
    add("nan-left", "branch source;branch table rule", f"{branch(nan_kernel)};{table_branch(nan_kernel)}")
    add("nan-left", "order x=e0 n=3 o=0", ",".join(hexa(v) for v in ordered([1, 0, 0], nan_kernel, 0)))


def periodic_alias(add, rows):
    h = Q(1, 2 ** 53)
    cancel = [-h, h, 0, 0, 0]
    for n in (1, 2):
        v = effective(cancel)[1]
        b = [sum(Q(v[j]) - Q(cancel[j]) for j in range(r, 2, n)) for r in range(n)]
        add(f"residues-n{n}", "b_r", text(b))
        signals = [("e0", [1] + [0] * (n - 1)), ("one", [1] * n)]
        for label, x in signals:
            diff = [s - d for s, d in zip(define(x, v, 2), define(x, cancel, 2))]
            add(f"residues-n{n}", f"S-D x={label} o=0", text(diff))
    count = 0
    for n, s in product(range(1, 5), range(1, 5)):
        m = 2 * s + 1
        w = [Q(j * j - 3 * j + 1, 7) for j in range(m)]
        v = [w[m - 1 - j] for j in range(s)] + w[s:]
        b = [sum(v[j] - w[j] for j in range(r, s, n)) for r in range(n)]
        for c, i, k in product(range(m), range(n), range(n)):
            x = [int(t == k) for t in range(n)]
            delta = define(x, v, c)[i] - define(x, w, c)[i]
            if delta != sum(b[r] * x[(i + c - r) % n] for r in range(n)):
                fail(f"residue identity n={n} s={s}")
            count += 1
    add("identity", "unit inputs n<=4 s<=4 all centers", str(count))
    e = Q(EPS)
    for label, bb, o, x in (("b=-h", -e, 0, [1, 0]), ("b=+h", e, -3, [1, 0])):
        w = [0, 0, 0, 0, bb, 0, e]
        v = effective(w)[1]
        add("theorem-s3", f"{label} D;S o={o} x=(1,0)",
            f"{text(define(x, w, 3 + o))};{text(define(x, v, 3 + o))}")
    for case, i in (("alias-finite", 0), ("alias-overflow", 0)):
        row = rows[case, str(i)]
        add(case, "D;S;order;API 1.17.0;API 1.18.1", ";".join((row[2], row[3], row[4], row[6], row[8])))


def operations(add_alias, add_sign, add_cells, rows, cells_rows):
    """D, S, operation-order prediction and saved return on the same coordinate."""
    for case, i in (("finite-rounding", 1), ("rounding-cancels", 0), ("alias-overflow", 0),
                    ("sign", 0)):
        add = add_sign if case == "sign" else add_alias
        x, w, o, _ = arithmetic.CASES[case]
        row = rows[case, str(i)]
        y = ordered(x, w, o)[i]
        steps = UNMEASURED if math.isnan(y) else str(inexact_steps(x, w, o, i))
        if row[4] != hexa(y):
            fail(f"{case}: operation order differs from arithmetic.tsv")
        add(case, "D;S;order;inexact steps", f"{row[2]};{row[3]};{hexa(y)};{steps}")
        add(case, "API 1.17.0;API 1.18.1", f"{row[6]};{row[8]}")
    x, w = [0, M, 1], [0, 0, EPS]
    kind, eff = effective(w)
    add = add_cells
    add("pair-rounding-cells", "D;S;order",
        f"{text(define(x, w, 1)[:1])};{text(define(x, eff, 1)[:1])};{hexa(ordered(x, w, 0)[0])}")
    diag = sorted(r["diagnostic"].split(",")[0] for r in cells_rows if r["case"] == "Q-round")
    add("pair-rounding-cells", "diagnostic API 1.17.0,1.18.1", ",".join(diag))


def periodic_sign(add):
    for name, x in (("sign", [M, M, -M]), ("sign-negative", [-M, -M, M])):
        w = [2 * H, H, 4 * H]
        add(name, "D;S;order", f"{text(define(x, w, 1))};{text(define(x, effective(w)[1], 1))};"
            + ",".join(hexa(v) for v in ordered(x, w, 0)))
    w = [H, -H / 2, 0.0]
    add("length-one", "D;S;order", f"{text(define([1], w, 1))};{text(define([1], effective(w)[1], 1))};"
        f"{hexa(ordered([1], w, 0)[0])}")


def projections(add):
    x, w = [0, 0, 1], [0, 0, 0, 1]
    outputs = {mode: define(x, w, 0, mode, 3) for mode in MODES}
    for mode in MODES:
        add("three-coordinates", f"{mode} output", text(outputs[mode]))
    merged = sorted(a for a in MODES if outputs[a][1:] == outputs["nearest"][1:])
    add("three-coordinates", "classes with nearest after losing 0", ",".join(merged))
    origins = {o: define([1, 0, 0], [1, 0, 0, 0], o + 2) for o in range(-2, 2)}
    return outputs, origins


def origin_projection(add, origins):
    for o, y in origins.items():
        add("wrap-n3-m4", f"origin {o} output", text(y))
    full = [f"{a},{b}" for a, b in product(origins, repeat=2) if a < b and origins[a] == origins[b]]
    add("wrap-n3-m4", "full-length equal pairs", ";".join(full))
    lost = [f"{a},{b}" for a, b in product(origins, repeat=2)
            if a < b and origins[a][0] == origins[b][0] and origins[a] != origins[b]]
    add("wrap-n3-m4", "pairs merged when only position 0 arrives", ";".join(lost))
    y = {o: define([1, 0, 0, 0], [1, 0], o + 1, "nearest") for o in (-1, 0)}
    for o in (-1, 0):
        add("nearest-n4-m2", f"origin {o} output", text(y[o]))
    for arrived in ((2,), (0,), (0, 2)):
        values = {i: y[-1][i] for i in arrived}
        candidates = [o for o in (-1, 0) if all(y[o][i] == z for i, z in values.items())]
        state = "complete" if arrived == (0, 2) else "pending"
        add("nearest-n4-m2", f"arrived {arrived} candidates;receipt",
            f"{','.join(map(str, candidates))};{state}")
    w = [1, 0]
    add("n1-m2", "constant origin -1;0", f"{text(define([1], w, 0, 'constant', 3))};"
        f"{text(define([1], w, 1, 'constant', 3))}")


def fixed_cells(add, cells_rows):
    x, w = [0, 2 ** 52, 0], [Q(1, 2 ** 52), 0, 0]
    add("origin-erased", "order o=0;o=1",
        ",".join(hexa(v) for v in ordered(x, w, 0)) + ";" + ",".join(hexa(v) for v in ordered(x, w, 1)))
    for version in ("1.17.0", "1.18.1"):
        cases = sorted({r["case"] for r in cells_rows
                        if r["target"] == version and r["state"] == "accepted"})
        coordinates = sum(9 if case in ("P-transpose", "P-mirror") else 3 for case in cases)
        add("accepted", f"cells;coordinates {version}", f"{len(cases)};{coordinates}")


def compute(root):
    data = transpose.validate(root)
    rows = arithmetic.read_rows(root)
    cells.validate(root)
    with (root / "fixed-calls.tsv").open(newline="") as stream:
        cells_rows = list(csv.DictReader(stream, delimiter="\t"))
    table = {}

    def adder(claim):
        def add(case, quantity, value):
            key = (claim, case, quantity)
            if key in table:
                fail(f"duplicate computed key {key}")
            if not VALUE.fullmatch(value):
                fail(f"computed value outside the table alphabet {key}")
            table[key] = value
        return add

    finite_sum(adder("finite.sum"))
    wrap_transpose(adder("wrap.transpose"), data)
    mirror_weight(adder("mirror.weight"))
    kernel_branch(adder("kernel.branch"))
    periodic_alias(adder("periodic.alias"), rows)
    sign_add = adder("periodic.sign")
    periodic_sign(sign_add)
    cells_add = adder("fixed.cells")
    operations(adder("periodic.alias"), sign_add, cells_add, rows, cells_rows)
    _, origins = projections(adder("mode.projection"))
    origin_projection(adder("origin.projection"), origins)
    fixed_cells(cells_add, cells_rows)
    return table


def read_table(root, expected):
    """Reject empty, duplicate, missing, unregistered and out-of-range rows before values."""
    seen = {}
    with (root / "boundary.tsv").open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        if next(reader, None) != list(FIELDS):
            fail("boundary.tsv: header")
        for row in reader:
            if len(row) != len(FIELDS):
                fail("boundary.tsv: width")
            key = tuple(row[:3])
            if key[0] not in CLAIMS or key not in expected:
                fail(f"boundary.tsv: unregistered key {key}")
            if key in seen:
                fail(f"boundary.tsv: duplicate key {key}")
            if not VALUE.fullmatch(row[3]):
                fail(f"boundary.tsv: value outside range {key}")
            seen[key] = row[3]
    if not seen:
        fail("boundary.tsv: empty table")
    if seen.keys() != expected.keys():
        fail(f"boundary.tsv: missing {len(expected.keys() - seen.keys())} keys")
    if {key[0] for key in seen} != set(CLAIMS):
        fail("boundary.tsv: a claim has no example")
    return seen


def relations(table):
    """Statements of the reader limit table that do not depend on stored values."""
    get = table.__getitem__
    for d, want in ((51, "0/9"), (52, "6/9"), (53, "6/9")):
        case = f"one-sided-d{d}"
        if get(("wrap.transpose", case, "definition F^T vs R")) != "0/9":
            fail(f"{case}: definition matrices are not transposes")
        for label in ("order model F^T vs R", "order model R^T vs F",
                      "saved 1.17.0 F^T vs R", "saved 1.17.0 R^T vs F"):
            if get(("wrap.transpose", case, label)) != want:
                fail(f"{case}: {label} is not {want}")
        for label in ("saved 1.18.1 F^T vs R", "saved 1.18.1 R^T vs F"):
            if get(("wrap.transpose", case, label)) != UNMEASURED:
                fail(f"{case}: 1.18.1 basis responses must stay unmeasured")
    for case in ("finite-rounding", "rounding-cancels", "alias-overflow"):
        api = get(("periodic.alias", case, "API 1.17.0;API 1.18.1")).split(";")
        if api[1] != UNMEASURED:
            fail(f"{case}: 1.18.1 call must stay unmeasured")
    d, s, y, steps = get(("periodic.alias", "finite-rounding", "D;S;order;inexact steps")).split(";")
    if not (d == s and Q(float.fromhex(y)) != Q(s) and steps != "0"):
        fail("finite-rounding: error should remain after rounding")
    d, s, y, steps = get(("periodic.alias", "rounding-cancels", "D;S;order;inexact steps")).split(";")
    if not (d == s and Q(float.fromhex(y)) == Q(s) and steps != "0"):
        fail("rounding-cancels: rounding should cancel")
    d, s, y, _ = get(("periodic.alias", "alias-overflow", "D;S;order;inexact steps")).split(";")
    if not (d == s == "0" and y == "NaN"):
        fail("alias-overflow: n=1 pair sum should overflow")
    for key, value in table.items():
        if key[2] == "D;S;order;inexact steps":
            d, s, y, steps = value.split(";")
            if steps == "0" and Q(float.fromhex(y)) != Q(s):
                fail(f"{key}: exact intermediate steps must give the selected sum")
    d, s, y = get(("fixed.cells", "pair-rounding-cells", "D;S;order")).split(";")
    if not (Q(d) != Q(s) and Q(float.fromhex(y)) != Q(s)):
        fail("pair-rounding-cells: D, S and the order must differ")
    if get(("periodic.sign", "sign", "D;S;order;inexact steps")).split(";")[:2] != ["-1", "1"]:
        fail("sign: exact steps with opposite signs")
    if get(("kernel.branch", "nan-left", "branch source;branch table rule")) != "symmetric;general":
        fail("nan-left: the finite assumption is not visible")
    if get(("periodic.alias", "residues-n1", "b_r")) != "0":
        fail("residues-n1: cancellation")


def validate(root):
    """Structure of boundary.tsv against the registered keys, before any value."""
    expected = compute(root)
    return expected, read_table(root, expected)


def check(root, validated=None):
    expected, seen = validate(root) if validated is None else validated
    for key, value in expected.items():
        if seen[key] != value:
            fail(f"boundary {key}: table {seen[key]!r}, recomputed {value!r}")
    relations(expected)
    return f"boundary examples: {len(expected)} quantities, {len(CLAIMS)} claims"


def live():
    """Call the installed SciPy on the API-relevant examples; report the loaded build."""
    import numpy as np
    import scipy
    from scipy.ndimage import convolve1d
    calls = []
    for d in (51, 52, 53):
        for w in ((2.0 ** -d, 0, 0), (0, 0, 2.0 ** -d)):
            for k in range(3):
                calls.append(([float(i == k) for i in range(3)], w, 0))
    for name in ("finite-rounding", "rounding-cancels", "alias-overflow", "alias-finite", "sign", "sign-neg"):
        x, w, o, _ = arithmetic.CASES[name]
        calls.append((list(x), w, o))
        calls.append((list(x), arithmetic.effective(w), o))
    calls += [([1, 0, 0], (1.0, 3.0, -1.0), 0), ([1, 1, 1], (M, 1.0, 2.0 - M), 0),
              ([M, 1, M], (1, -1, 1), 0), ([0, M, 1], (0, 0, EPS), 0),
              ([1, 0, 0], (math.nan, 0.0, 1.0), 0)]
    agree = 0
    for x, w, o in calls:
        got = convolve1d(np.array(x, dtype=np.float64), np.array(w, dtype=np.float64),
                         axis=0, mode="wrap", origin=o, cval=0.0, output=np.float64)
        want = ordered(x, w, o)
        if [hexa(v) for v in got] != [hexa(v) for v in want]:
            fail(f"live x={x} w={w} o={o}: {[hexa(v) for v in got]} vs {[hexa(v) for v in want]}")
        agree += 1
    return f"loaded SciPy {scipy.__version__}, NumPy {np.__version__}: {agree}/{len(calls)} calls match the order model"


def main():
    root = Path(__file__).resolve().parent
    args = sys.argv[1:]
    if not args:
        print(check(root))
    elif args == ["--emit"]:
        writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for key, value in compute(root).items():
            writer.writerow((*key, value))
    elif args == ["--live"]:
        check(root)
        print(live())
    else:
        fail("use boundary.py [--emit | --live]")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, ImportError, csv.Error) as error:
        print(f"boundary: {error}", file=sys.stderr)
        sys.exit(1)
