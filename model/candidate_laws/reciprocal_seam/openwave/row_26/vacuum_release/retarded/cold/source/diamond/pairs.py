"""Eliminate the unknown compact second moment before comparing thermometer slopes."""

from itertools import combinations, product
from pathlib import Path
import json
import argparse
from math import pi
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.diamond import (
    clock,
)

HERE = Path(__file__).resolve().parent
RADII = (42, 48, 55)
HANDS = ("ordinary", "activation", "interval")


def ratio(a, b, ha, hb):
    # h = b_detector / L. For a positive compact transfer the target is
    # pi*(1-<r^2>/R^2), with <r^2> allowed to be signed for a contrast.
    return (b * b * hb - a * a * ha) / (pi * (b * b - a * a))


def run():
    original = json.loads((HERE / "readings.json").read_text())
    rows = []
    for t, w, (a, b) in product((334, 392), (1, 2, 4), combinations(RADII, 2)):

        def pair(n):
            small, large = (original[n][f"{r}/{t}/{w}"] for r in (a, b))
            return {hand: ratio(a, b, small[hand], large[hand]) for hand in HANDS}

        fine = pair("2048")
        coarse = pair("1024")
        rows.append(
            dict(
                wait=t,
                width=w,
                a=a,
                b=b,
                ratio=fine,
                coarse=coarse,
                shift=max(abs(fine[k] - coarse[k]) for k in HANDS),
            )
        )
    # In local comparison units use the same blank clock generator at
    # corresponding fractions of the small interval on nested centred copies.
    # A single profile attempting to supply both must miss one by this much.
    drift = []
    for a, b in combinations(RADII, 2):
        r = a / 2
        first = 1 / (1 - (r / a) ** 2)
        second = 1 / (1 - (r / b) ** 2)
        drift.append(
            dict(
                a=a,
                b=b,
                offset=r,
                small=first,
                large=second,
                minimum_absolute_error=abs(first - second) / 2,
            )
        )
    return dict(
        work=original["source"]["D"], plateau_bound=8 / pi**2, pairs=rows, drift=drift
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    obj = run()
    if p.parse_args().verify:
        clock.m.ruler.check(obj, json.loads((HERE / "pairs.json").read_text()))
        print("Verified all 18 pairs and the nested clock control.")
    else:
        print(json.dumps(obj, indent=2, allow_nan=False))
