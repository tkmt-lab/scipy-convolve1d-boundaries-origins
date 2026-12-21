"""Exact cyclic convolution and binary64 evaluation on the registered odd kernels."""
import csv
import math
import operator
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
EPS = 2.0 ** -52
VERSIONS = ("1.17.0", "1.18.1")
LANES = tuple(product(VERSIONS, ("convolve1d", "correlate1d"), ("wrap", "grid-wrap")))
ALIAS_HEADER = ["id", "branch", "tap_difference", "residue_sums", "response_difference"]
WITNESS_HEADER = ["version", "case", "family", "i", "branch", "definition",
                  "selected", "saved_api", "api_minus_definition"]
SUMMARY_KEYS = ("case_labels", "distinct_arguments", "model_coords", "symmetric_coords",
                "antisymmetric_coords", "general_coords", "saved_api_coords",
                "coords_different_from_definition", "sign_reversals",
                "sign_reversals_exact_guard_and_output", "coords_with_output_rounding")


def seeds():
    """(Signal, forward kernel) in the declared experiment order."""
    for name, gap in (("below", EPS / 2), ("equal", EPS), ("above", 3 * EPS / 2)):
        yield "sym-" + name, [1, 1, -1], [0.5, gap / 2, 0.5 + gap]
        yield "anti-" + name, [1, 1, 1, -2], [0.5, -gap / 2, -0.5 + gap]
    m = 2 ** 53
    yield "exact-flip", [m, m, -m], [EPS, EPS / 2, 2 * EPS]
    yield "exact-flip-neg", [-m, -m, m], [EPS, EPS / 2, 2 * EPS]
    yield "fused-control", [0, -2 * (1 + 2 * EPS), 1 + EPS], [1, 0, 2 * (1 + EPS)]
    yield "integer-sign-flip", [m, m, -m], [0.5, EPS / 2, 0.5 + EPS]
    yield "both-tests-pass", [2 ** 52, -(2 ** 52), 1], [0, 0, EPS / 2]
    yield "rounded-guard", [2 ** 52, -(2 ** 52), 1], [-2.0 ** -106, 0, EPS]
    yield "last-pair-fails", [2, -3, 5], [0.5, 2, -1, 2, 0.5 + 2 * EPS]
    yield "many-wrap", [3, -5], [1, 2, 0.5, -3, 1, -3, 0.5 + EPS, 2, 1]
    yield "one-sample", [-1], [0.5, -2, 0.5 + EPS]
    yield "round-pair", [m, 1, -m], [1, -1, 1]
    yield "round-product", [1 + EPS, -1, 2], [1 + EPS, 1, -2]
    yield "round-accumulator", [m, 1, -m], [1, 1, 2]
    yield "signed-zero", [0., -0., 1., -1.], [-0.]
    yield "impulse", [0, 0, 1, 0, 0, 0, 0], [2, -1, 4, 0, -3]


def cases():
    for name, x, forward in seeds():
        radius = len(forward) // 2
        for direction, weights in (("forward", forward), ("reversed", forward[::-1])):
            for origin in range(-radius, radius + 1):
                yield (f"{name}/{direction}/{origin}", tuple(map(float, x)),
                       tuple(map(float, weights)), origin)


def witness_cases():
    x = (0., 2.0 ** 52, 0.)
    for version in VERSIONS:
        if version == VERSIONS[0]:
            yield version, "B", "control", x, (3 * EPS, 0., 2 * EPS)
        for direction in ("F", "R"):
            for exponent in range(51, 54):
                weights = (2.0 ** -exponent, 0., 0.)
                if direction == "R":
                    weights = weights[::-1]
                yield version, direction + str(exponent), "threshold", x, weights


class Arithmetic:
    """Record any inexact elementary operation; retain the native sign of zero."""

    def __init__(self):
        self.inexact = False

    def op(self, fn, a, b):
        binary = fn(a, b)
        if Fraction(binary) != fn(Fraction(a), Fraction(b)):
            self.inexact = True
        return binary


def classify(w):
    s = len(w) // 2
    guard = Arithmetic()
    for name, fn, sign in (("symmetric", operator.sub, 1),
                           ("antisymmetric", operator.add, -1)):
        if all(abs(guard.op(fn, w[s-d], w[s+d])) <= EPS for d in range(1, s+1)):
            left = [sign * t for t in w[:s:-1]]
            return name, tuple(left) + w[s:], guard.inexact
    return "general", w, guard.inexact


def response(samples, weights):
    return sum(Fraction(a) * Fraction(b) for a, b in zip(samples, weights, strict=True))


def evaluated(samples, weights, branch):
    arithmetic = Arithmetic()
    s = len(weights) // 2
    multiply = operator.mul
    if branch == "general":
        y = arithmetic.op(multiply, samples[0], weights[0])
        for j in reversed(range(1, len(weights))):
            term = arithmetic.op(multiply, samples[j], weights[j])
            y = arithmetic.op(operator.add, y, term)
    else:
        y = arithmetic.op(multiply, samples[s], weights[s])
        pairing = operator.add if branch == "symmetric" else operator.sub
        for j in reversed(range(s + 1, len(weights))):
            pair = arithmetic.op(pairing, samples[j], samples[2*s-j])
            term = arithmetic.op(multiply, pair, weights[j])
            y = arithmetic.op(operator.add, y, term)
    return y, arithmetic.inexact


def samples_at(x, weights, origin, i):
    c = len(weights) // 2 + origin
    return [x[(i + c - j) % len(x)] for j in range(len(weights))]


def canonical_float(token):
    value = float.fromhex(token)
    if not math.isfinite(value) or value.hex() != token:
        raise ValueError(f"invalid finite binary64 token {token!r}")
    return value


def read_observations(filename, headers, bounds, key_width):
    with (HERE / filename).open(encoding="ascii", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", strict=True)
        if next(reader, None) != headers:
            raise ValueError(f"{filename}: missing or invalid columns")
        found = {}
        for row in reader:
            key = tuple(row[:key_width])
            if len(row) != len(headers) or key not in bounds or key in found:
                raise ValueError(f"{filename}: unexpected, repeated or malformed row {key}")
            values = tuple(map(canonical_float, row[key_width:]))
            if any(abs(value) > bounds[key] for value in values):
                raise ValueError(f"{filename}: magnitude outside finite experiment range {key}")
            found[key] = values
    if found.keys() != bounds.keys():
        raise ValueError(f"{filename}: missing registered observations")
    return found


def vector(values):
    return " ".join(map(str, values))


def periodic_tables(observed):
    totals = Counter()
    aliases = [ALIAS_HEADER]
    arguments = set()
    for label, x, w, origin in cases():
        totals["case_labels"] += 1
        arguments.add((tuple(t.hex() for t in x), tuple(t.hex() for t in w), origin))
        branch, effective, guard_rounded = classify(w)
        delta = [Fraction(b) - Fraction(a) for a, b in zip(w, effective)]
        residues = [sum(delta[r::len(x)]) for r in range(len(x))]
        differences = []
        for i in range(len(x)):
            samples = samples_at(x, w, origin, i)
            exact = response(samples, w)
            offset = i + len(w) // 2 + origin
            difference = sum(t * Fraction(x[(offset-r) % len(x)]) for r, t in enumerate(residues))
            if response(samples, effective) - exact != difference:
                raise ValueError(f"residue identity failed at {label} {i}")
            differences.append(difference)
            y, rounded = evaluated(samples, w, branch)
            readings = observed[label, str(i)]
            for lane, value in zip(LANES, readings, strict=True):
                if value.hex() != y.hex():
                    raise ValueError(f"{label} {i} {lane}: saved {value.hex()}, predicted {y.hex()}")
            opposite = Fraction(y) * exact < 0
            totals["model_coords"] += 1
            totals[branch + "_coords"] += 1
            totals["saved_api_coords"] += len(readings)
            totals["coords_different_from_definition"] += y != exact
            totals["sign_reversals"] += opposite
            totals["sign_reversals_exact_guard_and_output"] += opposite and not (rounded or guard_rounded)
            totals["coords_with_output_rounding"] += rounded
        aliases.append([label, branch, vector(delta), vector(residues), vector(differences)])
    totals["distinct_arguments"] = len(arguments)
    summary = [["key", "value"]] + [[key, str(totals[key])] for key in SUMMARY_KEYS]
    return aliases, summary


def witnesses(observed):
    rows = [WITNESS_HEADER]
    for version, case, family, x, w in witness_cases():
        branch, effective, _ = classify(w)
        for i in range(len(x)):
            samples = samples_at(x, w, 0, i)
            exact = response(samples, w)
            selected = response(samples, effective)
            y, rounded = evaluated(samples, w, branch)
            key = (version, case, str(i))
            value, = observed[key]
            # These particular impulse witnesses use exact elementary operations.
            if rounded:
                raise ValueError(f"{key}: unexpected rounding in the impulse witness")
            if y != selected or value.hex() != y.hex():
                raise ValueError(f"{key}: saved {value.hex()}, predicted {y.hex()}, selected {selected}")
            rows.append([version, case, family, str(i), branch, str(exact), str(selected),
                         str(Fraction(value)), str(Fraction(value) - exact)])
    return rows


def magnitude_bound(x, w):
    # The registered normal-range operations round at most once at each node,
    # with at most 11 nodes along a path. The factor 2 bounds their total growth.
    return 2 * len(w) * max(map(abs, w)) * max(map(abs, x))


def build():
    bounds = {(label, str(i)): magnitude_bound(x, w)
              for label, x, w, o in cases() for i in range(len(x))}
    observed = read_observations("periodic-observations.tsv",
                                 ["id", "i"] + ["/".join(lane) for lane in LANES], bounds, 2)
    bounds = {(v, name, str(i)): magnitude_bound(x, w)
              for v, name, _, x, w in witness_cases() for i in range(len(x))}
    threshold = read_observations("threshold-observations.tsv", ["version", "case", "i", "observed_hex"],
                                  bounds, 3)
    aliases, summary = periodic_tables(observed)
    return {"alias.tsv": aliases, "periodic.tsv": summary, "witnesses.tsv": witnesses(threshold)}, {}
