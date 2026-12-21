"""Build the seven numerical tables from the supplied observations and input families."""
import argparse
import csv
import hashlib
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import finite_tables
import fixed_tables
import periodic_tables

METRICS = (
    "finite_vectors", "finite_coords", "transpose_pairs", "mirror_matrices",
    "mode_pairs", "mode_distinct", "mode_equal", "origin_pairs", "origin_distinct",
    "origin_equal", "origin_saved_coords", "accepted_cells", "accepted_coords",
    "rounding_hold_cells", "excluded_cells",
)
TABLES = {
    "alias.tsv", "fixed-coordinates.tsv", "metrics.tsv", "mode-pairs.tsv",
    "origin-by-mode.tsv", "periodic.tsv", "witnesses.tsv",
}


def build_tables():
    tables = {}
    metrics = {}
    for source in (finite_tables, periodic_tables, fixed_tables):
        part, counts = source.build()
        if tables.keys() & part.keys() or metrics.keys() & counts.keys():
            raise ValueError("duplicate table or metric")
        tables.update(part)
        metrics.update(counts)
    if set(metrics) != set(METRICS):
        raise ValueError("incomplete or unregistered metric")
    tables["metrics.tsv"] = [("key", "value"), *((k, metrics[k]) for k in METRICS)]
    if tables.keys() != TABLES:
        raise ValueError("incomplete or unregistered table")

    return tables


def rebuild(out):
    if out.is_symlink() or not out.is_dir() or any(out.iterdir()):
        raise ValueError("choose an existing empty output directory")
    tables = build_tables()
    with TemporaryDirectory(dir=out) as tmp:
        stage = Path(tmp)
        fingerprints = []
        for name, rows in sorted(tables.items()):
            path = stage / name
            with path.open("w", encoding="utf-8", newline="") as stream:
                csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            fingerprints.append(f"{digest}  {name}\n")
        (stage / "outputs.sha256").write_bytes("".join(fingerprints).encode("ascii"))
        for path in sorted(stage.iterdir()):
            path.rename(out / path.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        rebuild(args.out)
    except (OSError, ValueError, KeyError, TypeError, IndexError, csv.Error, ArithmeticError) as exc:
        print(f"rebuild failed: {exc}", file=sys.stderr)
        return 1
    print("Rebuilt 7 tables and outputs.sha256.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
