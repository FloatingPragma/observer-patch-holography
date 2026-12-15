"""Static-centre radial test from local first-hit marginals at six source stops."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
LOCAL = "5f8f83c4677de77590ab49cef3ae8c310f024b04f2dee2db3fe2c080b17fa3f2"
GRID = 10**14
DENOM = 2**24
WRITES = [3, 7, 11, 15, 19, 23]
HOMES = [1597151118, 1597151113, 1597151115, 1597151112, 1597150788]
FILES = {
    "first_signal.json": "3780164bd7302a7954d376b47dc5caa374599486e4db749c522c909d9c7f77cd",
    "first_signal.npz": "f63a49adf6cbb41b813e058ac4b1166ec1d741905739e6cb0c0d622640aec4cf",
    "signal_later.json": "0db3091d1eb11f31cc89bf162f717f22436d6ec38913e41260091edb87a0a543",
    "signal_later.npz": "a162854305b655016c9835381e1978b2609d217737f6bf2f1a3b5e36a3c389f9",
}
MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
APERTURES = ("direct", "filtered")
EPS = F(5, 10**7)


def extract(directory):
    """Optional re-extraction from the team's two deposits. No source-code import."""
    import numpy as np

    for name, wanted in FILES.items():
        if sha256((directory / name).read_bytes()).hexdigest() != wanted:
            raise ValueError(f"wrong deposit: {name}")
    record = {}
    for stem in ("first_signal", "signal_later"):
        meta = json.loads((directory / (stem + ".json")).read_bytes())
        assert meta["manifest_sha256"] == MANIFEST and meta["observers_A_to_E"] == HOMES
        assert meta["grid"] == GRID and meta["calibration_grid"] == DENOM
        assert meta["calibration"] == ["blank", "left", "right", "same", "orthogonal"]
        with np.load(directory / (stem + ".npz"), allow_pickle=False) as tape:
            for end, axis in (("A", -1), ("E", -2)):
                cal = tape["calibration"].sum(axis=axis).tolist()
                clock = meta["clock_" + end]
                arm = record.setdefault(end, dict(clock=clock, pilots=cal))
                assert arm["pilots"] == cal and arm["clock"] == clock
                for panel, names in enumerate(meta["panels"]):
                    data = tape[str(panel)].sum(axis=axis)
                    for t in WRITES:
                        if f"0.{t}" not in names:
                            continue
                        ids = [names.index(f"{k}.{t}") for k in range(9)]
                        for setting, rows in zip(APERTURES, data, strict=True):
                            arm.setdefault(setting, []).append(rows[ids, ids].tolist())
    return record


def coefficients(pilots, slot):
    blank, left, right, same, orth = (F(row[slot], DENOM) for row in pilots)
    lsum = left + right
    return blank, lsum - 2 * blank, (same + orth) / 2 - lsum + blank, (same - orth) / 2


def interval(row, pilots, end, error):
    """Invert the first bin and one discriminating bin with rational endpoints."""
    slot = {"A": 1, "E": 3}[end]
    blank, a, c, d = coefficients(pilots, 0)
    assert (blank, c, d) == (0, 0, 0)
    _, lsum, offset, gain = coefficients(pilots, slot)
    first, target = F(row[0], GRID), F(row[slot], GRID)
    assert first > error and 2 * (target - error) > lsum * (first + error) / a

    def solve(e):
        occ = (first - e) / a
        return ((target + e) / occ**2 - lsum / occ - offset) / gain

    return solve(-error), solve(error)


def analyse(arm, end, setting, error):
    def trace(case):
        return [
            interval(rows[case], arm["pilots"], end, error) for rows in arm[setting]
        ]

    adjacent, any_outer = [], []
    best = []
    for k in range(9):
        values = trace(k)
        gaps = {
            (i, j, h): values[j][0] - max(values[i][1], values[h][1])
            for i, j, h in combinations(range(6), 3)
        }
        local = [gaps[j - 1, j, j + 1] for j in range(1, 5)]
        best.append(max(local))
        adjacent.append([WRITES[j + 1] for j, gap in enumerate(local) if gap > 0])
        any_outer.append(
            sorted({WRITES[j] for (_, j, _), gap in gaps.items() if gap > 0})
        )
    return dict(
        adjacent=adjacent,
        any_outer=any_outer,
        least_best_margin=round(float(min(best)), 9),
    )


def report(records):
    totals = {}
    for end, arm in records.items():
        totals[end] = {
            setting: {
                str(error): analyse(arm, end, setting, error)
                for error in (F(1, 10**12), EPS)
            }
            for setting in APERTURES
        }
    return dict(
        manifest_sha256=MANIFEST,
        inputs_sha256=FILES,
        homes=HOMES,
        source_writes=WRITES,
        axes=["source write", "case 0..8", "local hits 1..6 then miss"],
        grid=GRID,
        pilot_grid=DENOM,
        marginals=records,
        peaks=totals,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify", type=Path, help="carrier_motion directory for optional tape check"
    )
    args = parser.parse_args()
    saved = json.loads(OUT.read_bytes())
    raw = extract(args.verify) if args.verify else saved["marginals"]
    if report(raw) != saved:
        raise ValueError("timing receipt differs")
    print(json.dumps(saved["peaks"], separators=(",", ":")))
