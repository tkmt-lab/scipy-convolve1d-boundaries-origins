"""Recompute the rational sums and binary64 pair evaluations in arithmetic.tsv."""
import csv
import hashlib
import math
import os
import re
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path
from typing import NamedTuple


class Input(NamedTuple):
    signal: tuple
    weights: tuple
    origin: int
    positions: tuple


H = 2.0 ** -53
M = 2.0 ** 53
CANCEL = (-H, H, 0, 0, 0)
SIGN = (2 * H, H, 4 * H)
CASES = {
    "alias-finite": Input((2.0 ** 100,), CANCEL, 0, (0,)),
    "alias-overflow": Input((2.0 ** 1023,), CANCEL, 0, (0,)),
    "finite-rounding": Input((1, -M, M), (1, 1, 1), 0, (0, 1, 2)),
    "dyadic-control": Input((0.5, 0.25, 0.125), (H, 2 * H, 2 * H), -1, (1,)),
    "integer-control": Input((2, -1, 3, 4, 0), (1, 2, 3, 2, 1), 1, (2,)),
    "nonzero-overflow": Input((2.0 ** 1023,), (H, 0, H), 0, (0,)),
    "unit-residues": Input((1, 0), CANCEL, 0, (0, 1)),
    "rounding-cancels": Input((0, 1, -1, -M, M), (1, 1, 1, 1, 1), 0, (0,)),
    "sign": Input((M, M, -M), SIGN, 0, (0, 1, 2)),
    "sign-neg": Input((-M, -M, M), SIGN, 0, (0, 1, 2)),
}
FIELDS = ("case", "i", "D", "S", "order_w", "order_v",
          "api117_w", "api117_v", "api118_w", "api118_v")
MISSING = "unmeasured"
VERSIONS = ("1.17.0", "1.18.1")
FILTERS = ("3ae56ebdfc58ee26cb1b3477aa211c13b57fe92ab3ebd004dda9b138f131bb8b",
           "b90b80d80d038859966aad1b775431fec16f4d45b79150eb8ca385d769584223")
NATIVE = ("241001f0eaa510a96ceaba9affed1e49c3387b8f2daaef10f986111303ee4941",
          "100424b75cdc0e0d0a42ef8a9df2f205597706c3567100bfe929f246b2a33df0")
NUMPY_CORE = "ba96467ae494babaf7c3458b09cc03c4200c2e10010860d80e452ffb8b01c8cd"


def encode(number):
    if math.isnan(number):
        return "NaN"
    if math.isinf(number):
        return "+inf" if number > 0 else "-inf"
    return float(number).hex()


def effective(w):
    s = len(w) // 2
    if any(abs(float(w[j]) - float(w[-1-j])) > 2.0 ** -52 for j in range(s)):
        raise ValueError("symmetric branch required by this table")
    return tuple(reversed(w[s+1:])) + w[s:]


def definition(x, w, o, i):
    c = len(w) // 2 + o
    return sum(Fraction(weight) * Fraction(x[(i+c-j) % len(x)])
               for j, weight in enumerate(w))


def pair_order(x, w, o, i):
    s = len(w) // 2
    center = i + o
    y = float(w[s]) * float(x[center % len(x)])
    for d in range(s, 0, -1):
        pair = float(x[(center-d) % len(x)]) + float(x[(center+d) % len(x)])
        y = y + pair * float(w[s+d])
    return encode(y)


def residue_test():
    for n in (1, 2):
        v = effective(CANCEL)
        b = [sum(Fraction(v[j]) - Fraction(CANCEL[j])
                 for j in range(r, 2, n)) for r in range(n)]
        if b != ([0] if n == 1 else [Fraction(H), -Fraction(H)]):
            raise ValueError("residue coefficients")
        signals = [tuple(int(k == j) for k in range(n)) for j in range(n)]
        signals.append((1,) * n)
        for x, o, i in product(signals, range(-2, 3), range(n)):
            delta = definition(x, v, o, i) - definition(x, CANCEL, o, i)
            projected = sum(z * x[(i+2+o-r) % n] for r, z in enumerate(b))
            if delta != projected:
                raise ValueError("unit/constant residue witness")


def smallest_sign():
    # m=1 has no pair to replace. A length-three kernel already suffices at n=1.
    w = (H, -H/2, 0)
    x = (1,)
    v = effective(w)
    if (definition(x, w, 0, 0), definition(x, v, 0, 0), pair_order(x, w, 0, 0)) != (
            Fraction(H)/2, -Fraction(H)/2, encode(-H/2)):
        raise ValueError("length-one sign witness")


def read_rows(root):
    keys = {(case, str(i)) for case, inp in CASES.items() for i in inp.positions}
    rows = {}
    with (root / "arithmetic.tsv").open(encoding="utf-8", newline="") as f:
        table = csv.reader(f, delimiter="\t")
        if next(table, None) != list(FIELDS):
            raise ValueError("arithmetic.tsv header")
        for row in table:
            if len(row) != len(FIELDS):
                raise ValueError("arithmetic.tsv width")
            key = tuple(row[:2])
            if key not in keys or key in rows:
                raise ValueError("arithmetic.tsv unexpected or duplicate key")
            for token in row[2:4]:
                if len(token) > 700 or not re.fullmatch(r"-?[0-9]+(/[1-9][0-9]*)?", token):
                    raise ValueError("rational value outside table range")
                try:
                    value = Fraction(token)
                except (ValueError, ZeroDivisionError) as error:
                    raise ValueError("invalid rational") from error
                if str(value) != token or abs(value) > 2**1023:
                    raise ValueError("noncanonical or out-of-range rational")
            sign = key[0] in ("sign", "sign-neg")
            # Measured columns: both 1.17 calls for the eight paired cases,
            # and the original kernel in both releases for the sign cases.
            absent = {7, 9} if sign else {8, 9}
            for j in range(4, len(row)):
                token = row[j]
                if j in absent:
                    if token != MISSING:
                        raise ValueError("unexpected observation")
                elif token not in ("NaN", "+inf"):
                    if len(token) > 40 or not token.startswith(("0x", "-0x")):
                        raise ValueError("invalid binary64 value")
                    try:
                        f64 = float.fromhex(token)
                    except OverflowError as error:
                        raise ValueError("binary64 value out of range") from error
                    if not math.isfinite(f64) or token != f64.hex():
                        raise ValueError("noncanonical binary64 value")
            rows[key] = row
    if set(rows) != keys:
        raise ValueError("arithmetic.tsv missing keys")
    return rows


def check(root, rows=None):
    if rows is None:
        rows = read_rows(Path(root))
    residue_test()
    smallest_sign()
    for (name, index), row in rows.items():
        x, w, o, _ = CASES[name]
        i = int(index)
        v = effective(w)
        y = pair_order(x, w, o, i)
        z = pair_order(x, v, o, i)
        wanted = [str(definition(x, w, o, i)), str(definition(x, v, o, i)), y, z]
        if row[2:6] != wanted:
            raise ValueError(f"arithmetic {name}[{i}] definitions/order")
        for obs, predicted in zip(row[6:], (y, z, y, z)):
            if obs != MISSING and obs != predicted:
                raise ValueError(f"arithmetic {name}[{i}] API {obs} vs {predicted}")


def live(root, version):
    """Repeat the calls with observations for a pinned installed Linux build."""
    if version not in VERSIONS:
        raise ValueError("unknown SciPy version")
    check(root)
    records = read_rows(Path(root))
    j = VERSIONS.index(version)
    for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[var] = "1"
    import numpy as np
    from numpy._core import _multiarray_umath
    import scipy
    from scipy import ndimage
    from scipy.ndimage import _nd_image, _filters
    if scipy.__version__ != version or np.__version__ != "2.3.5":
        raise ValueError("requested release could not be loaded")
    for mod, digest in ((_filters, FILTERS[j]), (_nd_image, NATIVE[j]), (_multiarray_umath, NUMPY_CORE)):
        if hashlib.sha256(Path(mod.__file__).read_bytes()).hexdigest() != digest:
            raise ValueError(f"loaded module checksum: {mod.__name__}")
    calls = 0
    coordinates = 0
    for name, (x, w, o, positions) in CASES.items():
        for side, weights in (("original", w), ("replaced", effective(w))):
            column = 6 + 2*j + int(side == "replaced")
            if all(records[name, str(i)][column] == MISSING for i in positions):
                continue
            args = dict(input=np.array(x, dtype=np.float64), weights=np.array(weights, dtype=np.float64),
                        origin=o, mode="wrap", axis=0, output=np.float64, cval=0.)
            y = ndimage.convolve1d(**args)
            if y.shape != (len(x),) or y.dtype != np.float64:
                raise ValueError("live output shape or dtype")
            for i in positions:
                if encode(y[i]) != records[name, str(i)][column]:
                    raise ValueError(f"live {name} {side} {i}")
                coordinates += 1
            calls += 1
    return calls, coordinates

def main():
    root = Path(__file__).resolve().parent
    args = sys.argv[1:]
    if not args:
        check(root)
        print("arithmetic: reference and recorded values agree")
    elif len(args) == 2 and args[0] == "--live" and args[1] in VERSIONS:
        calls, coordinates = live(root, args[1])
        print(f"SciPy {args[1]}: {calls} calls, {coordinates} coordinates")
    else:
        raise ValueError("use arithmetic.py [--live {1.17.0,1.18.1}]")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, ImportError, csv.Error) as error:
        print(f"arithmetic: {error}", file=sys.stderr)
        sys.exit(1)
