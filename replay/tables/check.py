"""Verify the schema, key coverage, count bounds and bytes of the seven tables."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import re
import sys

import rebuild

ROOT = Path(__file__).resolve().parent
REFERENCE_SHA = "05f423fdde8cf1c4bb673529bdfc1f449ef569d961ee2313853012297aec271e"
LIMIT = 2 * 1024 * 1024
MODES = ("constant", "mirror", "nearest", "reflect", "wrap")
VERSIONS = ("1.17.0", "1.18.1")
BRANCHES = {"general", "symmetric", "antisymmetric"}
HEADERS = {
    "alias.tsv": "id branch tap_difference residue_sums response_difference",
    "fixed-coordinates.tsv": "target_version case_id i j status branch D H regression_api version_api",
    "metrics.tsv": "key value",
    "mode-pairs.tsv": "mode_a mode_b distinct equal equal_at_x_only",
    "origin-by-mode.tsv": "mode groups calls actual_calls pairs distinct equal saved_coords empty_calls",
    "periodic.tsv": "key value",
    "witnesses.tsv": "version case family i branch definition selected saved_api api_minus_definition",
}

# Dimensions (signal length, kernel length) define every legal origin and vector width.
ALIAS = {f"{sym}-{side}": (n, 3) for sym, n in (("sym", 3), ("anti", 4))
         for side in ("below", "equal", "above")}
ALIAS.update(dict.fromkeys(("exact-flip", "exact-flip-neg", "fused-control", "integer-sign-flip",
                            "both-tests-pass", "rounded-guard", "round-pair", "round-product",
                            "round-accumulator"), (3, 3)))
ALIAS.update({"last-pair-fails": (3, 5), "many-wrap": (2, 9), "one-sample": (1, 3),
              "signed-zero": (4, 1), "impulse": (7, 5)})
LABELS = sum(2 * k for n, k in ALIAS.values())
COORDS = sum(2 * k * n for n, k in ALIAS.values())
PERIODIC_MAX = {
    "case_labels": LABELS, "distinct_arguments": LABELS, "saved_api_coords": COORDS * 8,
    **dict.fromkeys(("model_coords", "symmetric_coords", "antisymmetric_coords", "general_coords",
                     "coords_different_from_definition", "sign_reversals",
                     "sign_reversals_exact_guard_and_output", "coords_with_output_rounding"), COORDS),
}

LENGTHS = range(1, 7)
SIGNALS = sum(n + 1 for n in LENGTHS)
KERNELS = sum(k + 1 for k in LENGTHS)
CENTERS = sum(k * (k + 1) for k in LENGTHS)
CALLS = SIGNALS * CENTERS  # per mode
FULL = sum(n * (n + 1) for n in LENGTHS) * CENTERS
PAIRS = SIGNALS * sum(k * (k - 1) // 2 * (k + 1) for k in LENGTHS)
MODE_PAIRS = set(combinations(MODES, 2))
P_CASES = tuple("P-sum-" + m for m in MODES) + ("P-transpose", "P-mirror")
ENDS = tuple(f"{direction}{d}" for direction in ("F", "R") for d in (51, 52, 53))
Q_CASES = tuple("Q-" + end for end in ENDS) + ("Q-round",)
MATRIX = {"P-transpose", "P-mirror"}
METRIC_MAX = {
    "finite_vectors": len(MODES) * CALLS, "finite_coords": len(MODES) * FULL,
    "transpose_pairs": len(LENGTHS) * CENTERS,
    "mirror_matrices": (len(LENGTHS) - 1) * sum(k // 2 + 1 for k in LENGTHS if k % 2),
    **dict.fromkeys(("mode_pairs", "mode_distinct", "mode_equal"), CALLS * len(MODE_PAIRS)),
    **dict.fromkeys(("origin_pairs", "origin_distinct", "origin_equal"), len(MODES) * PAIRS),
    "origin_saved_coords": len(MODES) * FULL,
    "accepted_cells": len(P_CASES) + len(VERSIONS) * len(ENDS),
    "rounding_hold_cells": len(VERSIONS),
    "excluded_cells": (len(VERSIONS) - 1) * len(P_CASES),
    "accepted_coords": 3 * (len(P_CASES) - len(MATRIX)) + 9 * len(MATRIX) + 3 * len(VERSIONS) * len(ENDS),
}


def demand(condition, message):
    if not condition:
        raise ValueError(message)


def read_file(path):
    demand(path.is_file() and not path.is_symlink(), f"{path.name}: expected a regular file")
    demand(0 < path.stat().st_size <= LIMIT, f"{path.name}: empty or oversized")
    raw = path.read_bytes()
    demand(raw.endswith(b"\n") and b"\r" not in raw, f"{path.name}: expected LF-terminated lines")
    return raw, raw.decode("ascii").removesuffix("\n").split("\n")


def coverage(actual, expected, label):
    missing = sorted(expected - actual)
    extra = sorted(actual - expected)
    demand(not missing and not extra, f"{label}: missing={missing[:1]}, unregistered={extra[:1]}")


def fingerprint_table(path):
    raw, lines = read_file(path)
    result = {}
    for line in lines:
        m = re.fullmatch(r"([0-9a-f]{64})  ([a-z-]+\.tsv)", line)
        demand(m is not None, f"{path.name}: invalid fingerprint record")
        digest, name = m.groups()
        demand(name not in result, f"{path.name}: duplicate {name}")
        result[name] = digest
    coverage(set(result), set(HEADERS), path.name)
    demand(list(result) == sorted(result), f"{path.name}: unordered names")
    demand(len(set(result.values())) == len(result), f"{path.name}: duplicate fingerprint")
    return raw, result


def bounded(text, high):
    demand(re.fullmatch(r"0|[1-9][0-9]{0,9}", text) is not None, "expected a nonnegative integer")
    value = int(text)
    demand(value <= high, f"count {value} exceeds {high}")
    return value


def rational(text, low, high):
    demand(re.fullmatch(r"-?(?:0|[1-9][0-9]{0,99})(?:/[1-9][0-9]{0,99})?", text) is not None,
           "expected an integer or a reduced fraction")
    value = Fraction(text)
    demand(str(value) == text and low <= value <= high, "fraction is noncanonical or out of range")
    return value


def registered_keys(name):
    if name == "metrics.tsv":
        return set(METRIC_MAX)
    if name == "periodic.tsv":
        return set(PERIODIC_MAX)
    if name == "mode-pairs.tsv":
        return MODE_PAIRS
    if name == "origin-by-mode.tsv":
        return set(MODES)
    if name == "alias.tsv":
        return {f"{family}/{direction}/{c - k // 2}" for family, (_, k) in ALIAS.items()
                for direction in ("forward", "reversed") for c in range(k)}
    if name == "fixed-coordinates.tsv":
        return {(v, case, str(i), j) for v in VERSIONS
                for case in (P_CASES + Q_CASES if v == VERSIONS[0] else Q_CASES)
                for i in range(3) for j in (("0", "1", "2") if case in MATRIX else ("",))}
    return {(v, case, str(i)) for v in VERSIONS
            for case in (ENDS + ("B",) if v == VERSIONS[0] else ENDS) for i in range(3)}


def row_key(name, row):
    if name == "mode-pairs.tsv":
        return tuple(row[:2])
    if name == "fixed-coordinates.tsv":
        return tuple(row[:4])
    if name == "witnesses.tsv":
        return row[0], row[1], row[3]
    return row[0]


def validate_row(name, row):
    if name in ("metrics.tsv", "periodic.tsv"):
        maxima = METRIC_MAX if name == "metrics.tsv" else PERIODIC_MAX
        bounded(row[1], maxima[row[0]])
    elif name == "mode-pairs.tsv":
        distinct, equal, at_x = (bounded(x, CALLS) for x in row[2:])
        demand(distinct + equal == CALLS and at_x <= equal, "invalid mode partition")
    elif name == "origin-by-mode.tsv":
        maxima = (SIGNALS * KERNELS, CALLS, CALLS, PAIRS, PAIRS, PAIRS, FULL, CALLS)
        groups, calls, actual, pairs, distinct, equal, saved, empty = (
            bounded(x, limit) for x, limit in zip(row[1:], maxima))
        demand(groups <= calls and actual <= calls and empty <= calls, "invalid origin counts")
        demand(distinct + equal == pairs and calls - empty <= saved <= 6 * (calls - empty),
               "invalid origin partition or sample count")
    elif name == "alias.tsv":
        n, k = ALIAS[row[0].split("/")[0]]
        demand(row[1] in BRANCHES, "unregistered branch")
        # Threshold bounds each changed tap by approximately one binary64 epsilon.
        # The signal has magnitude <= 2^54; allow a full kernel's worth of such terms.
        for field, size, bound in zip(row[2:], (k, n, n), (Fraction(1, 2**51), Fraction(k, 2**51), 8 * k)):
            items = field.split(" ")
            demand(len(items) == size, "incorrect vector length")
            for item in items:
                rational(item, -bound, bound)
    elif name == "fixed-coordinates.tsv":
        case = row[1]
        hold = case == "Q-round"
        demand(row[4] == ("rounding_hold" if hold else "accepted"), "invalid status")
        demand(row[5] == fixed_branch(case), "invalid branch")
        for i in (6, 7, 8, 9):
            if i == 8 and hold:
                demand(row[i] == "", "hold cell contains a regression value")
            else:
                # Each P value has |sum| <= 84; a mirror matrix weight is at most 2.
                rational(row[i], -168, 168)
    elif name == "witnesses.tsv":
        case = row[1]
        demand(row[2] == ("control" if case == "B" else "threshold"), "invalid family")
        demand(row[4] == fixed_branch("Q-" + case), "invalid branch")
        d, h, api = (rational(x, 0, 3) for x in row[5:8])
        delta = rational(row[8], -3, 3)
        demand(delta == api - d and h == api, "inconsistent witness values")


def fixed_branch(case):
    if case.startswith("P-"):
        return ""
    return "general" if case.endswith("51") else "symmetric"


def table(path):
    raw, lines = read_file(path)
    name = path.name
    columns = HEADERS[name].split()
    demand(lines[0].split("\t") == columns, f"{name}: invalid columns")
    demand(len(lines) > 1, f"{name}: header without data")
    legal = registered_keys(name)
    values = {}
    for number, line in enumerate(lines[1:], start=2):
        row = line.split("\t")
        try:
            demand(len(row) == len(columns), "invalid column count")
            key = row_key(name, row)
            demand(key in legal, f"unregistered key {key}")
            demand(key not in values, f"duplicate key {key}")
            values[key] = row
            validate_row(name, row)
        except ValueError as error:
            raise ValueError(f"{name}:{number}: {error}") from error
    coverage(set(values), legal, name)
    return raw, values


def check(out):
    demand(out.is_dir() and not out.is_symlink(), "expected a regular output directory")
    coverage({entry.name for entry in out.iterdir()}, set(HEADERS) | {"outputs.sha256"}, "output files")
    frozen, distributed = fingerprint_table(ROOT / "outputs.sha256")
    _, declared = fingerprint_table(out / "outputs.sha256")
    parsed = {name: table(out / name) for name in HEADERS}

    # Reproduce all values from the bundled observations after structural checks.
    for name, rows in rebuild.build_tables().items():
        raw, observed = parsed[name]
        expected = {}
        demand(list(rows[0]) == HEADERS[name].split(), f"{name}: computed header differs")
        for record in rows[1:]:
            row = [str(cell) for cell in record]
            key = row_key(name, row)
            demand(key not in expected, f"{name}: duplicate computed key {key}")
            expected[key] = row
        coverage(set(observed), set(expected), name)
        for key, row in expected.items():
            for column, found, wanted in zip(HEADERS[name].split(), observed[key], row, strict=True):
                if found != wanted:
                    raise ValueError(f"{name} {key} {column}: observed={found!r}, recomputed={wanted!r}")
        demand(list(observed) == list(expected), f"{name}: row order differs")
        actual = sha256(raw).hexdigest()
        demand(actual == declared[name] == distributed[name],
               f"{name}: distributed={distributed[name]}, computed={actual}, declared={declared[name]}")
    demand(sha256(frozen).hexdigest() == REFERENCE_SHA, "reference fingerprint table has changed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--paper", type=Path, help="compare the visible technical note values and units")
    args = parser.parse_args()
    try:
        check(args.out)
        if args.paper is not None:
            from paper_metrics import check as check_paper
            check_paper(args.paper, args.out / "metrics.tsv")
    except (ValueError, OSError, KeyError, IndexError, TypeError, ArithmeticError) as error:
        print(f"FAIL {error}", file=sys.stderr)
        return 1
    print("OK seven tables: keys, values and SHA-256")
    if args.paper is not None:
        print(f"OK {len(METRIC_MAX)} visible technical note values and units")
    return 0


if __name__ == "__main__":
    sys.exit(main())
