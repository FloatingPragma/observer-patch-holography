"""Reporter-free order preparations, receiver training, and one-unit probe trials."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "acquire.py"))
A, M = PREVIOUS["A"], PREVIOUS["M"]
LAB = M["LAB"]
FLIGHT = run_path(str(HERE.parents[3] / "read.py"))["flight"]


def acquire(level):
    row, chart, sites, dose, *_ = M["calibration"](level)
    a, b, y, z, receiver = sites[:5]
    raw = LAB["load"](HERE.parent / "books.json.gz")[str(level)]
    opening = A["specimens"](level)[-1][f"{a}/1"][2]
    release, fresh = A["release"], A["fresh"]
    cases, probes = {}, {}
    for size in (dose, dose + 1, dose + 2):
        cases[size] = {}
        # Supplies an independent local word-boundary calibration for this size.
        grants = {a: size, b: size}
        pooled = A["N"]["reserve"](opening, grants)
        A["N"]["advance_reserved"](pooled, grants)
        assert pooled.settled
        pooled_cut = len(
            bytes.fromhex(fresh(opening, pooled, [receiver])[str(receiver)])
        )
        for left, right in M["PAIR"]:
            bank = opening
            steps = []
            key = f"{left}{right}"
            for bit in (left, right):
                for buyer in (a, b) if bit == 0 else (b, a):
                    nxt = release(bank, buyer, size)
                    steps.append(
                        fresh(bank, nxt, chart if size == dose else [receiver])
                    )
                    bank = nxt
            own = [s[str(receiver)] for s in steps]
            cases[size][key] = dict(cut=pooled_cut, own=own)
            if size != dose:
                continue
            assert steps == raw["runs"][key]["steps"]
            probes[key] = {}
            for h in (y, z, receiver):
                probe = release(bank, h, 1)
                pages = fresh(bank, probe, chart)
                path, end = FLIGHT(pages, h, chart, row["sink"])
                assert path and end == row["sink"]
                repeated = release(probe, h, 1)
                probes[key][h] = dict(pages=pages, primed=fresh(probe, repeated, chart))
    return dict(receiver=receiver, dose=dose, sizes=cases, probes=probes)


def calibrate(level):
    _, _, sites, dose, *_ = M["calibration"](level)
    a, b, _, _, receiver = sites[:5]
    opening = A["specimens"](level)[-1][f"{a}/1"][2]
    cases = {}
    for size in (dose, dose + 1, dose + 2):
        grants = {a: size, b: size}
        pooled = A["N"]["reserve"](opening, grants)
        A["N"]["advance_reserved"](pooled, grants)
        assert pooled.settled
        cases[size] = {
            state: [
                A["fresh"](bank, A["release"](bank, h, size + 1), [receiver])[
                    str(receiver)
                ]
                for h in (a, b)
            ]
            for state, bank in (("opening", opening), ("pooled", pooled))
        }
    return cases


if __name__ == "__main__":
    flags = set(sys.argv[1:])
    if not __debug__ or flags - {"--calibrate", "--record"}:
        raise SystemExit("Use assertions and valid flags.")
    calibration = "--calibrate" in flags
    body = {n: (calibrate if calibration else acquire)(n) for n in (1, 2)}
    LAB["archive"](
        HERE / ("calibration.json.gz" if calibration else "books.json.gz"),
        body,
        "--record" in flags,
    )
