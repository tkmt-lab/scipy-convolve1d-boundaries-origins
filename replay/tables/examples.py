"""Recompute the worked numerical examples, using exact rationals except where marked."""
from fractions import Fraction as Q
from itertools import combinations
from math import isnan
import sys


EPS = Q(1, 2**52)
MODES = ("wrap", "nearest", "reflect", "mirror", "constant")


def unit(n, j):
    return tuple(int(i == j) for i in range(n))


def read(x, p, mode):
    n = len(x)
    if 0 <= p < n:
        return x[p]
    if mode == "constant":
        return 3
    if mode == "nearest":
        return x[0] if p < 0 else x[-1]
    if mode == "wrap":
        return x[p % n]
    if n == 1:
        return x[0]
    # Fold repeatedly at a sample (mirror) or halfway outside it (reflect).
    offset = int(mode == "reflect")
    while p < 0 or p >= n:
        p = -p - offset if p < 0 else 2*(n-1) - p + offset
    return x[p]


def defined(x, w, origin=0, mode="wrap"):
    center = len(w)//2 + origin
    return tuple(sum(k * read(x, i + center - j, mode)
                     for j, k in enumerate(w)) for i in range(len(x)))


def effective(w):
    half = len(w)//2
    pairs = list(zip(w[:half], reversed(w[half+1:])))
    # Operands are exactly representable dyadics. Subtraction/addition is binary64.
    if all(abs(float(l) - float(r)) <= EPS for l, r in pairs):
        return tuple(r for _, r in pairs) + w[half:]
    if all(abs(float(l) + float(r)) <= EPS for l, r in pairs):
        return tuple(-r for _, r in pairs) + w[half:]
    return w


def matrix(n, w, origin=0, mode="wrap"):
    return tuple(zip(*(defined(unit(n, j), w, origin, mode) for j in range(n))))


def differences(a, b):
    return sum(left != right for u, v in zip(a, b) for left, right in zip(u, v))


def show(v):
    if isinstance(v, tuple):
        return "(" + ",".join(map(show, v)) + ")"
    return str(v)


def match(claim, example, got, wanted):
    if got != wanted:
        raise ValueError(f"{claim} {example}: expected {show(wanted)}, got {show(got)}")
    print(claim, example, show(got), sep="\t")


def run():
    print("claim_id", "example", "calculated_value", sep="\t")
    # Left neighbour, right neighbour, and a distant left sample.
    for mode, wanted in zip(MODES, [(11, 5, 7), (5, 11, 5), (5, 11, 7),
                                    (7, 7, 7), (3, 3, 3)]):
        match("finite.sum", "extension/" + mode,
              tuple(read((5, 7, 11), p, mode) for p in (-1, 3, -5)), wanted)
    match("finite.sum", "singleton-mirror", read((7,), -9, "mirror"), 7)
    match("finite.sum", "constant-offset", defined((0, 0), (0, 1), -1, "constant"), (3, 0))

    w = (1, 2, 3, 4)
    transpose = tuple(zip(*matrix(3, w, -2)))
    match("wrap.transpose", "m>n/even-origin",
          differences(transpose, matrix(3, w[::-1], 1)), 0)
    match("wrap.transpose", "wrong-even-origin",
          differences(transpose, matrix(3, w[::-1], 0)), 9)
    h = (EPS, 0, 0)
    selected_transpose = tuple(zip(*matrix(3, effective(h))))
    match("wrap.transpose", "selected-impulse-matrix/different-entries",
          differences(selected_transpose, matrix(3, effective(h[::-1]))), 6)

    a = matrix(3, (1, 0, 1), mode="mirror")
    match("mirror.weight", "A01,A10,W0*A01,W1*A10",
          (a[0][1], a[1][0], a[0][1], 2*a[1][0]), (2, 1, 2, 2))

    l, r = -Q(1, 2**106), EPS
    match("kernel.branch", "guard/exact-abs,rounded-abs",
          (abs(l-r), Q(abs(float(l)-float(r)))), (EPS + Q(1, 2**106), EPS))
    x = (0, 2**52, 0)
    for d in (51, 52, 53):
        t = Q(2**52, 2**d)
        for side, tap in (("first", 0), ("last", 2)):
            w = tuple(Q(a, 2**d) for a in unit(3, tap))
            original = defined(x, w)
            selected = defined(x, effective(w))
            expected = tuple(t*a for a in unit(3, tap))
            if d == 51:
                expected_selected = expected
            else:
                expected_selected = (0, 0, 0) if tap == 0 else (t, 0, t)
            match("kernel.branch", f"{side}/{d}/D,H,delta0",
                  (original, selected, selected[0]-original[0]),
                  (expected, expected_selected, expected_selected[0]-expected[0]))
    w = (0, 0, EPS)
    individual = tuple(k if abs(k) > EPS else 0 for k in w)
    match("kernel.branch", "single-tap-filter,selected/i=0",
          (defined(x, individual)[0], defined(x, effective(w))[0]), (0, 1))

    # Two left-half coefficients coincide modulo n=2 when s=3.
    w = (-EPS/2, 0, EPS/2, 0, 0, 0, 0)
    delta = tuple(h-k for h, k in zip(effective(w), w))
    match("periodic.alias", "s>n/residues", tuple(sum(delta[r::2]) for r in range(2)), (0, 0))
    w = (0, 0, 0, -EPS, EPS)
    delta = tuple(h-k for h, k in zip(effective(w), w))
    match("periodic.alias", "constant-signal,impulse",
          (defined((1, 1), delta), defined((1, 0), delta)), ((0, 0), (EPS, -EPS)))
    # Identically zero coefficients. The paired floating-point path first overflows.
    z = float(2**1023)
    match("periodic.alias", "zero-kernel/exact,pair-operation-is-NaN",
          (defined((2**1023,), (0, 0, 0))[0], isnan(0.0*(z+z))), (0, True))

    m = 2**53
    w = (EPS, EPS/2, 2*EPS)
    for polarity in (1, -1):
        x = tuple(polarity*t for t in (m, m, -m))
        terms = tuple(w[j]*x[(1-j) % 3] for j in range(3))
        match("periodic.sign", f"x-sign/{polarity}/terms,D0,H0",
              (terms, defined(x, w)[0], defined(x, effective(w))[0]),
              (tuple(polarity*t for t in (2, 1, -4)), -polarity, polarity))

    w = (1, 0)
    for mode, last in (("constant", 3), ("nearest", 1)):
        match("mode.projection", mode + "/ramp,impulse-last",
              (defined(tuple(i-1 for i in range(5)), w, mode=mode),
               defined(unit(5, 4), w, mode=mode)[-1]), ((0, 1, 2, 3, 3), last))

    candidates = [defined(unit(3, 0), unit(4, 0), o) for o in range(-2, 2)]
    match("origin.projection", "o=-2,-1,0,1", tuple(candidates),
          tuple(unit(3, j) for j in (0, 2, 1, 0)))
    for size in range(4):
        preserving = [s for s in combinations(range(3), size)
                      if len({tuple(y[i] for i in s) for y in candidates}) == len(set(candidates))]
        if preserving:
            break
    match("origin.projection", "first-minimum", preserving[0], (0, 1))
    match("origin.projection", "o=-1,0/at-i=0", (candidates[1][0], candidates[2][0]), (0, 0))

    n, k = range(1, 7), range(1, 7)
    largest_sample = max(abs(i-1) for length in n for i in range(length))
    largest_weight = max(sum(range(1, length+1)) for length in k)
    match("finite.sum", "abs-sample,weight-l1,absolute-sum-bound",
          (largest_sample, largest_weight, largest_sample*largest_weight), (4, 21, 84))
    # Seven vector/matrix cases for the finite family, plus the six threshold cases.
    p = [3]*len(MODES) + [3*3]*2
    q = [3 for _ in ("first", "last") for d in (51, 52, 53)]
    match("fixed.cells", "accepted/1.17.0-cells,coords/1.18.1-cells,coords",
          (len(p+q), sum(p+q), len(q), sum(q)), (13, 51, 6, 18))
    x, w = (0, 2**53, 1), (0, 0, EPS)
    rounded = float(x[2]) + float(x[1])
    match("fixed.cells", "round/i=0/exact-pair,rounded-pair,H,prediction",
          (x[2]+x[1], int(rounded), defined(x, effective(w))[0], Q(float(EPS)*rounded)),
          (2**53+1, 2**53, 2+EPS, 2))


if __name__ == "__main__":
    try:
        run()
    except (ValueError, ArithmeticError, IndexError) as exc:
        print(exc, file=sys.stderr)
        sys.exit(1)
