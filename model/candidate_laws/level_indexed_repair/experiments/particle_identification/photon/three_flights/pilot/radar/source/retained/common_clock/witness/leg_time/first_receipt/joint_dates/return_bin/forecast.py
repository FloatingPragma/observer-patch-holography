"""Return-bin predictions from calibrated guide records, without the closing 1950 page."""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path
from runpy import run_path
import json
import sys


@dataclass(frozen=True)
class Stop:
    receiver: int
    payer: int
    intake_bin: int
    issue_bin: int
    doors: tuple


@dataclass(frozen=True)
class Flight:
    launch_bin: int
    payer: int
    stops: tuple
    lengths: tuple


def prepare(guide, row):
    _, _, _, receivers, legs = row
    route = [a[0] for a, _, _ in legs]
    lookup = guide["RELAY"]["P"]["peers"]
    source = 1950
    assert route[0] == source and len(route) == len(set(route))

    def payer(u):
        (p,) = set(lookup(u)) - set(route)
        return p

    def before(u, entry):
        return sum(j < entry for j in receivers[u])

    launch_bin = before(source, legs[0][0][1])
    stops = []
    for i, u in enumerate(route[1:], 1):
        _, receive, _ = legs[i - 1]
        issue, _, _ = legs[i]
        assert receive[0] == issue[0] == u and receive[1] < issue[1]
        arrival = before(u, receive[1])
        departure = before(u, issue[1])
        in_port = lookup(u).index(route[i - 1])
        out_port = lookup(u).index((route + [source])[i + 1])
        assert departure - arrival in (0, 1)
        stops.append(
            Stop(
                u,
                payer(u),
                arrival,
                departure,
                (in_port, out_port, departure - arrival),
            )
        )
    # Only purchases by the final worker are used for the last leg. The experiment
    # identity below has no terminal entry, closing pilot count or route key.
    return Flight(
        launch_bin, payer(source), tuple(stops), tuple(length for _, _, length in legs)
    )


def table(path):
    data = json.loads(path.read_text())

    def decode(book):
        return {tuple(map(int, k.split("/"))): Q(v) for k, v in book.items()}

    return decode(data["wait"]), decode(data["phase"])


def open_bins(lo, hi):
    return tuple(range(floor(lo), ceil(hi))) if lo < hi else ()


def predict(flight, pars, instrument, gain=Q(1, 200)):
    waits, phases = pars
    source_phase = phases[1950, flight.payer]
    launch_min = launch_min_outer = flight.launch_bin + source_phase
    launch_max = launch_max_outer = launch_min + 1

    def read(phase, n, elapsed_lo, elapsed_hi):
        nonlocal launch_min, launch_min_outer, launch_max, launch_max_outer
        launch_min = max(launch_min, phase + n - elapsed_lo)
        launch_min_outer = max(launch_min_outer, phase + n - elapsed_hi)
        launch_max = min(launch_max, phase + n + 1 - elapsed_hi)
        launch_max_outer = min(launch_max_outer, phase + n + 1 - elapsed_lo)

    lo = hi = Q(0)
    for i, (near, far) in enumerate(flight.lengths):
        lo += gain * near
        hi += gain * far
        if i == len(flight.stops):
            break
        stop = flight.stops[i]
        selected = (
            instrument == "all" or instrument == "last" and i == len(flight.stops) - 1
        )
        if selected:
            read(phases[stop.receiver, stop.payer], stop.intake_bin, lo, hi)
        wait = waits[stop.doors]
        lo += wait
        hi += wait
        if selected:
            read(phases[stop.receiver, stop.payer], stop.issue_bin, lo, hi)
    if launch_min_outer >= launch_max_outer:
        return ()
    assert launch_min < launch_max, "source-origin uncertainty boundary"
    guaranteed = open_bins(
        launch_min + hi - source_phase, launch_max + lo - source_phase
    )
    possible = open_bins(
        launch_min_outer + lo - source_phase, launch_max_outer + hi - source_phase
    )
    assert guaranteed == possible, "return-bin uncertainty boundary"
    return possible


def run(guide, table_dir):
    from collections import Counter

    rows = list(guide["archive"]())
    for sample in ("held", "all"):
        scores = {s: Counter() for s in ("launch", "last", "all")}
        control_counts = Counter()
        for row in rows:
            key = row[0]
            sense, branch, _, exit = key.split("/")
            name = f"{sense}_{branch}_{exit}" if sample == "held" else "all"
            pars = table(table_dir / (name + ".json"))
            flight = prepare(guide, row)
            bins = {mode: predict(flight, pars, mode) for mode in scores}
            # The scorer alone sees 1950's terminal entry or the closing pilot count.
            final = row[4][-1][1]
            assert final[0] == 1950
            measured = sum(j < final[1] for j in row[3][1950])
            assert flight.launch_bin + len(flight.lengths) // 2 == measured
            assert len(flight.lengths) % 2 == 0
            altered = predict(flight, pars, "last", gain=Q(0))
            altered_grade = (
                "contra"
                if not altered
                else ("inside" if measured in altered else "miss") + str(len(altered))
            )
            control_counts[altered_grade] += 1
            for mode, pred in bins.items():
                category = (
                    "upstream contradiction"
                    if not pred
                    else ("inside" if measured in pred else "miss") + str(len(pred))
                )
                scores[mode][category] += 1
            print(
                sample,
                key,
                "launch",
                flight.launch_bin,
                "predicted",
                bins,
                "observed",
                measured,
            )
        print(
            sample, "counts", scores, "zero-g fixed last relay control", control_counts
        )
        if sample == "held":
            assert scores["launch"] == {"inside2": 16}
            assert scores["last"] == {"inside1": 8, "inside2": 8}
            assert scores["all"] == {"inside1": 4, "upstream contradiction": 12}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run(
        run_path(
            str(
                Path(sys.argv[1])
                if len(sys.argv) > 1
                else Path(__file__).resolve().parents[1] / "guide.py"
            )
        ),
        Path(__file__).with_name("tables"),
    )
