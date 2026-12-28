"""Infer a held sign and yield using only reference-shutter paid threshold reports."""

from collections import Counter
from fractions import Fraction as F
import gzip
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
older = runpy.run_path(str(HERE.parent / "read.py"))
LEVELS = tuple(
    map(
        F,
        (
            "0.001",
            "0.045",
            "0.05",
            "0.05625",
            "0.999",
            "1.001",
            "1.10",
            "1.11",
            "2.25",
            "3.75",
            "3.999",
            "4.001",
        ),
    )
)
SHUTTERS = ("dark", "R", "E", "T", "RE", "RT", "ET", "RET")
TRAIN = SHUTTERS[:-2]
POSITIONS = {"R": 0, "E": 6, "T": 19}


def intervals(rows, roster, source, shutters):
    bounds = {}
    for shutter in shutters:
        name = f"{source if 'R' in shutter else 'blank'}/{shutter}"
        bits = [older["bit"](frame, roster) for frame in rows[name]["coherent"]]
        assert len(bits) == len(LEVELS) and bits == sorted(bits, reverse=True)
        bounds[shutter] = (
            max([F(0)] + [x for x, b in zip(LEVELS, bits) if b]),
            min(x for x, b in zip(LEVELS, bits) if not b),
        )
    return bounds


def calibrate(rows, roster, source):
    bounds = intervals(rows, roster, source, TRAIN)
    # Allow a common additive nonnegative background anywhere below its
    # independently bracketed upper endpoint on the dark preparation.
    dark = bounds["dark"][1]
    low = min(bounds[s][0] for s in "RET") - dark
    high = max(bounds[s][1] for s in "RET")
    dark_pair = max(bounds[s][1] for s in ("RE", "RT"))
    # The real overlap with r is at most -strength for either other source.
    strength = low - dark_pair / 2
    assert strength > 0 and low > 0
    # Longitudinal overlap >=strength²/high. The absolute perpendicular
    # overlap is <= high-strength²/high by Cauchy–Schwarz.
    projection = strength**2 / high
    assert projection <= high
    overlap = 2 * projection - high
    held = 2 * low + 2 * overlap
    assert low == F(998, 1000) and high == F(1001, 1000) and dark_pair == F(9, 160)
    assert held > F(15, 4)
    return overlap, held


def prediction(shutter):
    pos = [] if shutter == "dark" else [POSITIONS[c] for c in shutter]
    center, radius = F(len(pos)), F(0)
    for left, right in combinations(pos, 2):
        re, _, error = older["moment"](4, right - left)
        center += 2 * re
        radius += 2 * error
    return center, radius


def main():
    with gzip.open(HERE / "books.json.gz") as stream:
        new = json.load(stream)
    original = older["load"](HERE.parent / "books.json.gz")
    roster, rows = new["roster"], new["rows"]
    assert (
        len(rows) == 12 and len(new["order"]) == 12 and set(new["order"]) == set(rows)
    )
    assert [k.split("/")[1] for k in new["order"][-3:]] == ["ET", "RET", "RET"]
    for source in ("flight", "replacement"):
        overlap, held = calibrate(rows, roster, source)
        for shutter in SHUTTERS:
            active = "R" in shutter
            section = source if active else "blank"
            row = rows[f"{section}/{shutter}"]
            capture = original["cases"][f"{section}/0"]["capture"]
            assert row["capture"] == capture
            assert (
                older["paired"](capture, roster).total()
                == ({"flight": 16, "replacement": 1, "blank": 0}[section])
            )
            for u, w in capture.items():
                assert row["science"][u].startswith(w)
            steps = [
                417 if i in [POSITIONS[s] for s in shutter if s in POSITIONS] else 167
                for i in range(20)
            ]
            assert older["incoming"](row["science"], roster, 160) == steps
            pays = older["paired"](row["science"], roster)
            extras = steps[int(active) :]
            assert pays == older["paired"](capture, roster) + Counter(
                (u, v) for u in extras for v in roster[str(u)]
            )
            funds = Counter(row["funding"])
            assert funds == Counter(extras * 3) + Counter(
                [1943, 1992] if active else []
            )
            assert sum(funds.values()) + int(active) == 60
            assert all(str(u) not in row["science"] for u in (1943, 1992))
            center, error = prediction(shutter)
            population = 0 if shutter == "dark" else len(shutter)
            for key, y, r in (
                ("coherent", center, error),
                ("reset", F(population), F(0)),
            ):
                obs = [older["bit"](f, roster) for f in row[key]]
                assert obs == [older["threshold"](y, r, x) for x in LEVELS]
            if active:
                other = rows[f"replacement/{shutter}"]
                assert (
                    row["coherent"] == other["coherent"]
                    and row["reset"] == other["reset"]
                )
        # Secondary check: for any common additive amplitude response with
        # fixed background, the triple power is a signed sum of the other seven.
        measured = intervals(rows, roster, source, SHUTTERS)
        plus = ("RE", "RT", "ET", "dark")
        minus = ("R", "E", "T")
        lo = sum(measured[s][0] for s in plus) - sum(measured[s][1] for s in minus)
        hi = sum(measured[s][1] for s in plus) - sum(measured[s][0] for s in minus)
        assert (lo, hi) == (F("1.091"), F("1.11125"))
        assert lo < measured["RET"][0] < measured["RET"][1] < hi
    assert overlap > F("0.87843") and held > F("3.75287")
    print("Reference shutters force overlap > 0.87843 and held ET > 3.75287.")
    print(
        "Paid held ET is between 3.999 and 4.001 for the common apparatus. Both reference preparations match."
    )
    for s in SHUTTERS:
        y, r = prediction(s)
        print(f"{s:4}  [{float(y - r):.7f}, {float(y + r):.7f}]")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
