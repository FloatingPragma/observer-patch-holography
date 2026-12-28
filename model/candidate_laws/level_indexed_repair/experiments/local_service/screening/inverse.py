"""Infer one source and unknown dose from two final waiting-receiver counts.

Verify the archive with the standard library. --native additionally reproduces
every surviving candidate on a fresh stock-four opening using native payments.
The reported equality uses just the two counts; incoming slots are audit data.
"""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
analysis = runpy.run_path(str(HERE / "read.py"))
HELD = (0, 1)


def opening_sides(raw):
    # Both laboratories independently let each station pay all three native doors.
    # The recorded first issue is its ready side before this exposure.
    sides = []
    for src in HELD:
        sides.append(
            [
                next(b % 8 for b in bytes.fromhex(book) if b % 8 < 3)
                for book in raw["calibration"][str(src)]
            ]
        )
    assert sides[0] == sides[1] == raw["initialHands"]
    return sides[0]


def target(books):
    counts = []
    for v in HELD:
        report = books[v]
        if isinstance(report, str):
            words = bytes.fromhex(report)
            assert all(3 <= b % 8 < 6 for b in words)
            counts.append(len(words))
        else:
            assert report[:3] == [0, 0, 0]
            counts.append(sum(report[3:]))
    return counts


def simulate(doors, initial, source, maximum):
    """Ordered native single-unit routing until a receiver or original collector."""
    hands = initial.copy()
    received = [[0, 0, 0], [0, 0, 0]]
    counts = [0, 0]
    for amount in range(1, maximum + 1):
        u = source
        while u not in HELD and u != len(doors):
            v = doors[u][hands[u]]
            hands[u] = (hands[u] + 1) % 3
            if v in HELD:
                received[v][doors[v].index(u)] += 1
                counts[v] += 1
            u = v
        yield amount, counts.copy(), [r.copy() for r in received]


def native_witness(prep, module, source, dose, raw):
    # A fresh simultaneous grant of the candidate's total dose. Only the two
    # waiting gates' books enter the reported counts.
    phase = module["exposure"](prep, source, dose, (0, 1), True)[0]
    total = target(phase)
    by_contact = []
    for gate in HELD:
        tally = [0, 0, 0]
        for b in bytes.fromhex(phase[gate]):
            payer = raw["receivers"][gate][b % 8 - 3]
            tally[raw["neighbours"][gate].index(payer)] += 1
        by_contact.append(tally)
    return total, by_contact


def check(with_native):
    experiments = []
    bounds_checked = 0
    native = runpy.run_path(str(HERE / "acquire.py")) if with_native else None
    for seed in (1879, 1901):
        d = json.loads(gzip.decompress((HERE / f"books-{seed}.json.gz").read_bytes()))
        dirs = opening_sides(d)
        fields, _ = analysis["calibrate"](d)
        cold = (
            native["Settlement"](
                native["prepare"](0, seed=seed, placement=1, stock=4)
            ).advance()
            if native
            else None
        )
        for held_standard in (2, 3):
            measurement = target(d["trials"][f"193/{held_standard}"]["01"][0])
            boxes = analysis["possible_sources"](fields, measurement)
            matches = []
            for source, (lo, hi) in boxes.items():
                for dose, counts, by_contact in simulate(
                    d["neighbours"], dirs, source, hi
                ):
                    if dose < lo:
                        continue
                    bounds_checked += 1
                    if native:
                        actual = native_witness(cold, native, source, dose, d)
                        assert actual == (counts, by_contact)
                    if counts == measurement:
                        matches.append(
                            dict(
                                source=source,
                                dose=dose,
                                counts=counts,
                                finalCredits=[
                                    d["openingCredits"][v] + counts[v] for v in HELD
                                ],
                                incomingByPhysicalDoor=by_contact,
                            )
                        )
            expected = {
                (1879, 2): [(2, 193), (2, 194)],
                (1879, 3): [(3, 193), (5, 192), (11, 192)],
                (1901, 2): [(2, 193), (4, 194), (10, 194)],
                (1901, 3): [(3, 193), (5, 194), (11, 194)],
            }
            assert [(row["source"], row["dose"]) for row in matches] == expected[
                seed, held_standard
            ]
            experiments.append(
                dict(
                    seed=seed,
                    observedCounts=measurement,
                    analyticCandidates=boxes,
                    exactMatches=matches,
                )
            )
    assert bounds_checked == 240
    return dict(
        exposures=experiments,
        sourceDosePairsTested=bounds_checked,
        scope="One unknown positive integer dose at one of the 36 forwarding stations. Only the two waiting gates' total receipts enter the inverse. Their opening credits, the physical roster and reset to the locally calibrated initial doors belong to the apparatus.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--native", action="store_true")
    cli.add_argument("--record", action="store_true")
    opt = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    if opt.record and not opt.native:
        cli.error("Record the receipt after verifying fresh native counts")
    out = check(opt.native)
    raw = json.dumps(out, indent=2) + "\n"
    path = HERE / "inverse.json"
    if opt.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(
        "All 240 bounded source/dose candidates checked;",
        sum(len(t["exactMatches"]) for t in out["exposures"]),
        "matches.",
    )
