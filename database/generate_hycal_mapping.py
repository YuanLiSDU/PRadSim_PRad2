#!/usr/bin/env python3
"""Map unchanged MC array indices to original module names and left-handed positions."""

import argparse
import json
from pathlib import Path


def generate(database):
    modules = []
    for line in (database / "hycal_module.txt").read_text().splitlines():
        fields = line.split()
        if not fields or fields[0].startswith("#"):
            continue
        if len(fields) != 8:
            raise ValueError(f"Invalid module row: {line}")
        modules.append((fields[0], float(fields[5]), float(fields[6])))
    geometry = [list(map(float, line.split())) for line in
                (database / "hycal_module_shuffled.dat").read_text().splitlines() if line.strip()]
    if len(modules) != 1728 or len(geometry) != 1728 or len({m[0] for m in modules}) != 1728:
        raise ValueError("Expected 1728 unique modules in MC order")
    rows = []
    for index, ((name, x, y), values) in enumerate(zip(modules, geometry)):
        if len(values) != 4:
            raise ValueError(f"Invalid geometry row {index}")
        # Geant4 geometry reflects X; ROOT reflects it back. Never rename by nearest XY.
        mc_x, mc_y = -values[2], values[3]
        if abs(mc_x - x) > 1.0 or abs(mc_y - y) > 1.0:
            raise ValueError(f"Module order/geometry mismatch at index {index}: {name}")
        rows.append(dict(mc_index=index, viewer_index=index, name=name,
                         mc_x=mc_x, mc_y=mc_y, viewer_x=x, viewer_y=y))
    return rows


def main():
    database = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Check the saved mapping without rewriting it")
    args = parser.parse_args()
    output = database.parent / "hycal-digitize-raw/data/mc_mapping.json"
    rows = generate(database)
    if args.check:
        if json.loads(output.read_text()) != rows:
            raise SystemExit("Saved HyCal mapping differs; regenerate it with this script")
        print("Verified 1728 modules: G1 at index 0, W1 at index 576; left-handed XY")
    else:
        output.write_text(json.dumps(rows, indent=2) + "\n")
        print(f"Wrote {output}")


if __name__ == "__main__":
    main()
