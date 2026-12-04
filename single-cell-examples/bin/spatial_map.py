#!/usr/bin/env python3
"""Print a spot-level spatial map from a coordinates table.

Each spot is drawn as one character: low-count spots are '.', spots
dominated by LYZ (a myeloid marker) are 'M', spots dominated by EPCAM
(an epithelial marker) are 'E'. Standard library only — no matplotlib.
"""

import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")

MIN_TOTAL = 50     # spots below this count are drawn as '.'
MIN_EXPR = 20      # marker expression needed to claim a compartment


def symbol(row):
    if row["total"] < MIN_TOTAL:
        return "."
    if row["LYZ"] >= MIN_EXPR and row["LYZ"] > row["EPCAM"]:
        return "M"
    if row["EPCAM"] >= MIN_EXPR and row["EPCAM"] > row["LYZ"]:
        return "E"
    return "o"


def main():
    with open(os.path.join(DATA, "spatial.csv"), newline="") as fh:
        spots = list(csv.DictReader(fh))
    for row in spots:
        row["x"], row["y"] = int(row["x"]), int(row["y"])
        row["LYZ"], row["EPCAM"], row["total"] = (int(row["LYZ"]), int(row["EPCAM"]),
                                                  int(row["total"]))

    xs = sorted({s["x"] for s in spots})
    ys = sorted({s["y"] for s in spots}, reverse=True)
    grid = {(s["x"], s["y"]): symbol(s) for s in spots}

    print("spatial map ('.' low counts, 'M' LYZ-high, 'E' EPCAM-high):\n")
    print("    " + " ".join(f"x{x}" for x in xs))
    for y in ys:
        row = "  ".join(grid[(x, y)] for x in xs)
        print(f"y{y}  {row}")

    print("\nper-region summary:")
    print(f"{'region':<18}{'spots':>6}{'mean_LYZ':>9}{'mean_EPCAM':>12}{'mean_total':>11}")
    regions = {"LYZ-high (M)": "M", "EPCAM-high (E)": "E", "low counts (.)": "."}
    for name, sym in regions.items():
        sel = [s for s in spots if grid[(s["x"], s["y"])] == sym]
        if not sel:
            continue
        n = len(sel)
        print(f"{name:<18}{n:>6}{sum(s['LYZ'] for s in sel) / n:>9.0f}"
              f"{sum(s['EPCAM'] for s in sel) / n:>12.0f}{sum(s['total'] for s in sel) / n:>11.0f}")


if __name__ == "__main__":
    main()
