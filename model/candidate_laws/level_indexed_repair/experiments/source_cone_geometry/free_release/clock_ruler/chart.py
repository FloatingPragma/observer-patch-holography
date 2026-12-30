"""Read the three stations' actual receipts on the provisional two-baseline chart."""

from argparse import ArgumentParser
from fractions import Fraction as F
import gzip
import json
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def clocks(arm):
    """(period, offset) in H periods, relative to each station's opening count."""
    reflector = (F(3, 4), F(1, 16)) if arm == "C3" else (F(21, 16), F(-57, 32))
    return {"H": (F(1), F(0)), "T": reflector, "X": (F(3, 4), F(1, 16))}


def held_echoes(arm):
    # Both source-silent programmes have completed replies on every arm.
    result = {}
    for name, folder, budget in (
        ("T", HERE, "6+3"),
        ("X", HERE / "second_baseline", "8"),
    ):
        with gzip.open(folder / "books.json.gz", "rt") as stream:
            panel = json.load(stream)["14"]
        trial = panel["trials"][arm]
        run = trial["continuation"][budget]
        rows = run["rounds"]["on_reply"]
        assert all(r["returned"] and r["bids"] == trial["opening_bids"] for r in rows)
        assert all(not r["words"].get(str(h)) for r in rows for h in panel["sources"])
        result[name] = run["edge"], rows, panel["roster"]
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source", choices=("C3", "blank", "direct"), default="C3")
    parser.add_argument(
        "--to", choices=("T", "X"), default="X", help="active reflector"
    )
    parser.add_argument(
        "--planck",
        action="store_true",
        help="apply the supplied H tick in seconds and speed c",
    )
    args = parser.parse_args()
    prepared = held_echoes(args.source)
    (h, target), rows, roster = prepared[args.to]
    ids = {"H": h, "T": prepared["T"][0][1], "X": prepared["X"][0][1]}
    assert ids[args.to] == target
    chart = clocks(args.source)
    d = 1 / 8 if args.to == "T" else sqrt(95 / 96) / 8
    units = run_path(str(HERE.parents[2] / "particle_identification/joint/scale.py"))
    print("H radar range on the supplied calibration:", f"{d:.8f} H light-ticks")
    if args.planck:
        print(
            f"At one Planck time per H tick and signal speed c: {d * units['C'] * units['PLANCK_TIME']:.5e} m"
        )
    for label, station in ids.items():
        q, offset = chart[label]
        print(f"{label} (…{station % 1_000_000:06d}), period {q}, offset {offset}")
        count = 0
        for volley, row in enumerate(rows, 1):
            for word in bytes.fromhex(row["words"].get(str(station), "")):
                op = word % 8
                if op < 3:
                    continue
                count += 1
                sender = roster[str(station)]["incoming"][op - 3]
                date = offset + count * q
                line = f"  volley {volley}, receipt +{count}, from …{sender % 1_000_000:06d}: chart date {date} H periods"
                if args.planck:
                    line += f" ({float(date) * units['PLANCK_TIME']:.5e} s relative to H's chosen origin)"
                print(line)


if __name__ == "__main__":
    main()
