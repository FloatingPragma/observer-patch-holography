"""Acquire the working contacts, two junction preparations, and their withdrawal controls."""

import argparse
from collections import deque
from dataclasses import replace
import gzip
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parents[1] / "charge_profile/scattering/acquire.py"))
GATE = 5
TRIPLES = ((3, 7, 19), (0, 2, 24))
SITES = range(38)


def opening(geometry, doors, gate):
    distances = {gate: 0}
    queue = deque([gate])
    while queue:
        site = queue.popleft()
        for other in doors[site]:
            if other in SITES and other not in distances:
                distances[other] = distances[site] + 1
                queue.append(other)
    hands = geometry.hand.copy()
    for site in SITES:
        if site != gate:
            nxt = min(v for v in doors[site] if distances.get(v) == distances[site] - 1)
            hands[site] = doors[site].index(nxt)
    bank = LAB["Settlement"](replace(geometry, hand=hands, mask=geometry.mask * 0))
    bank.advance()
    assert not (bank.credit + bank.debit).any()
    return bank


def funded(parent, amounts):
    bank = LAB["reserve"](parent, amounts)
    LAB["admit"](bank, amounts, limit=0)
    return bank


def calibrate(initial):
    result = {}
    for site in SITES:
        bank = funded(initial, {site: 3})
        samples = []
        for _ in range(3):
            before = bank.credit + bank.debit
            LAB["pay"](bank, site)
            samples.append(LAB["records"](bank, before))
        result[str(site)] = samples
    return result


def expose(parent, sources, gate, sequence, control):
    bank = funded(parent, dict.fromkeys(sources, 1))
    before = bank.debit + bank.credit
    if control == "first":
        for site in sources:
            LAB["pay"](bank, site)
    else:
        stations = [site for site in sequence if site != gate]
        # Each permitted service uses the native one-payment primitive. A full
        # scan with no success means that every permitted station refused.
        while True:
            issued = False
            for site in stations:
                code = LAB["mounted"](bank, site)
                if code == 0:
                    issued = True
                elif code != 8:
                    raise RuntimeError((site, code))
            if not issued:
                break
    books = LAB["records"](bank, before)
    cut = bank.credit + bank.debit
    while True:
        code = LAB["mounted"](bank, gate)
        if code == 8:
            break
        if code:
            raise RuntimeError((gate, code))
    return {"arrival": books, "withdrawal": LAB["records"](bank, cut)}


def acquire(reverse):
    geometry = LAB["prepare"](
        0, placement=1, seed=1879, stock=1, reverse_priority=reverse
    )
    doors = LAB["station_map"](geometry)
    initial = opening(geometry, doors, GATE)
    seq = list(reversed(SITES)) if reverse else list(SITES)
    runs = {}
    for stations in TRIPLES:
        tag = "-".join(map(str, stations))
        runs[tag] = {
            "full": expose(initial, stations, GATE, seq, "full"),
            "first": expose(initial, stations, GATE, seq, "first"),
        }
    pairs = {}
    for triple in TRIPLES:
        for src, dst in combinations(triple, 2):
            pairs[f"{src}-{dst}"] = expose(
                opening(geometry, doors, dst), (src,), dst, seq, "full"
            )
    return {
        "priority": geometry.priority[:38].tolist(),
        "calibration": calibrate(initial),
        "trials": runs,
        "pairs": pairs,
        "blank": expose(initial, (), GATE, seq, "full"),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    result = {key: acquire(key == "reversed") for key in ("ordinary", "reversed")}
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Verified all 76 contact calibrations and 22 exposure and withdrawal pairs.")
