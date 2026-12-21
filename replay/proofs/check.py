"""Validate the five input tables before replaying the nine claims."""
import csv
import sys
from pathlib import Path

import arithmetic
import boundary
import cells
import finite
import transpose


def main():
    if len(sys.argv) != 1:
        raise ValueError("run check.py in the copy of the packet to be checked")
    root = Path(__file__).resolve().parent
    finite_rows = finite.read_observations(root)
    transpose_rows = transpose.validate(root)
    arithmetic_rows = arithmetic.read_rows(root)
    cell_rows = cells.validate(root)
    boundary_rows = boundary.validate(root)

    finite.check(root, finite_rows)
    transpose_result = transpose.check(root, transpose_rows)
    arithmetic.check(root, arithmetic_rows)
    cell_result = cells.check(root, cell_rows)
    boundary_result = boundary.check(root, boundary_rows)
    print(f"finite.sum / mirror.weight / mode.projection / origin.projection: {len(finite_rows)} saved calls")
    print(transpose_result)
    print(f"periodic.alias / periodic.sign: {len(arithmetic_rows)} case-coordinate pairs")
    print(cell_result)
    print(boundary_result)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, csv.Error) as error:
        print(error, file=sys.stderr)
        sys.exit(1)
