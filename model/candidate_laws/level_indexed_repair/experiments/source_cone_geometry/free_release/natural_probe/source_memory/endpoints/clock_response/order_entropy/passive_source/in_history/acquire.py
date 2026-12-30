"""Free releases and independent optical returns during two ordered source purchases."""

import argparse
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "acquire.py"))
PULSES = run_path(
    str(HERE.parents[3] / "held_motion/live_ruler/pulse_ruler/acquire.py")
)
A, M, LAB = (SOURCE[k] for k in ("A", "M", "LAB"))


def acquire(level, offset):
    _, chart, sites, dose, *_ = M["calibration"](level)
    a, b, d, z, receiver = sites[:5]
    opening = A["specimens"](level)[-1][f"{a}/1"][2]
    mirror = next(v for v in chart[d][0] if v in chart)
    grants = {h: 24 for h, depth in PULSES["depth"](chart, d).items() if depth <= 6}
    reference = LAB["load"](HERE.parent / "books.json.gz")[str(level)]
    runs = {}
    for left, right in M["PAIR"]:
        bank = opening
        key = f"{left}{right}"
        steps, cuts = [], []
        for order in (left, right):
            for j, buyer in enumerate((a, b) if order == 0 else (b, a)):
                nxt = A["release"](bank, buyer, dose + offset)
                steps.append(A["fresh"](bank, nxt, [receiver]))
                bank = nxt
                if j == 0:
                    paths = {
                        h: A["fresh"](bank, A["release"](bank, h, 1), chart)
                        for h in (d, z, receiver)
                    }
                    shots = {
                        mode: PULSES["pulse"](bank, chart, d, mirror, grants, mode)
                        for mode in ("on", "wait", "mute")
                    }
                    cuts.append(dict(paths=paths, shots=shots))
        closure = PULSES["pulse"](bank, chart, d, mirror, grants, "on")
        own = [piece[str(receiver)] for piece in steps]
        assert own == reference["sizes"][str(dose + offset)][key]["own"]
        runs[key] = dict(own=own, cuts=cuts, closure=closure)
    return dict(sites=sites[:5], mirror=mirror, dose=dose + offset, runs=runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--held", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    offset = 2 if args.held else 0
    data = {level: acquire(level, offset) for level in (1, 2)}
    LAB["archive"](
        HERE / ("held.json.gz" if args.held else "books.json.gz"), data, args.record
    )
