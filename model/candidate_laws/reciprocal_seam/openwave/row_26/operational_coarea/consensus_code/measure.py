"""Reconstruct a marked optical aperture and the least size of its sharp exterior record."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json
import math
from pathlib import Path
import subprocess

from ...agreed_records.replay import read_kernel
from ...rim_capacity.acquire import outside_readers
from ...rim_capacity.full_cut import HERE as CIRCUIT
from .instrument import (
    CHARGE,
    HERE,
    JOURNALS,
    gap,
    load,
    neighbourhood,
    openings,
    ordering,
    panel,
    release,
    require,
    repair_terms,
    run,
)
from .optics import collider, survey
from .stock_transfer import transfer


def measure_code(peers, outer, kernel):
    """Use independent sharp stock readers with the closed address as common side information."""
    gateways = [(a, outer[a][0]) for a in peers[1:]]
    readers, _, digest = outside_readers(gateways)
    require(digest == kernel["digest"], "Different kernel")
    records = []
    launched = []
    for k in range(3):
        first = [s for s in range(3) if s != k][0]
        initial = list(openings(k))
        raw = [
            w
            for w in product([0], range(7), range(7))
            if kernel["columns"][f"6,{w[first]}"][0][0] != 6
        ]
        require(raw == initial, "Native first-birth mask")
        words = [
            tuple(reader[a] for reader, a in zip(readers, w[1:], strict=True))
            for w in initial
        ]
        # Each varying port is necessary, even with the opening known.
        counts = [len({w[j] for w in words}) for j in (0, 1)]
        require(
            len(set(words)) == len(initial) == math.prod(counts), "Sharp word capacity"
        )
        # A flight classified by its incoming signed current tells the outside the charge.
        sub = Counter(tuple(item[1] for item in w) for w in words)
        independent = Counter(tuple(CHARGE[u] for u in w[1:]) for w in initial)
        require(sub == independent, "Incorrect charged decoder")
        # Let the center also read its second enrolled neighbour and every
        # birth outcome. Only a parked letter can then require another report.
        spare = max(s for s in range(3) if s != k)
        history = Counter()
        by_load = Counter()
        for w in initial:
            for branch in repair_terms(6, w[first], Q(-3, 2)):
                require(branch.amplitude**2 == Q(1, 4), "Unequal birth weights")
                events = (branch.left, branch.right, branch.flux, branch.collar)
                history[events, w[spare]] += 1
                by_load[events, load(w[spare])] += 1
        require(
            len(history) == 28 and set(history.values()) == {1 if k == 0 else 7},
            "Wrong sharp refinement at center",
        )
        require(len(by_load) == 12, "Coarse load reader changed")
        launched.extend(w[1:] for w in initial)
        records.append(
            dict(
                ports=counts,
                full_words=len(words),
                load_only=len({(w[0][0], w[1][0]) for w in words}),
                charge_only=len(sub),
                central_sharp_histories=len(history),
                sharp_residual_words=min(history.values()),
                load_residual_histogram=dict(sorted(Counter(by_load.values()).items())),
                residual_size_histogram=dict(sorted(Counter(sub.values()).items())),
            )
        )
    joint = json.loads(
        subprocess.check_output(
            ["node", str(CIRCUIT / "exchange.mjs"), "--joint"],
            input=json.dumps(dict(seams=gateways, labels=launched)),
            text=True,
        )
    )
    require(
        joint["sha256"] == digest
        and joint["jointRecordsCheckedInBothOrders"] == len(launched),
        "Joint receiver comparison",
    )
    return dict(
        receivers=gateways, records=records, compared_in_both_orders=len(launched)
    )


def calibration(alphabet):
    delta = gap(alphabet)
    size = len(alphabet)
    nats = math.log(size)
    contrast = sum(delta[:2]) + delta[2] / 18
    return dict(
        pilot_letters=size,
        one_spare_contact_pair_gap=list(map(str, delta)),
        delta_E=str(contrast),
        entropy_gain=nats,
        entropy_per_contact_energy=nats / float(contrast),
        conditional_G_per_hexagon=1 / (4 * nats),
        conditional_G_regular_tick_units=3 * math.sqrt(3) / (4 * nats),
    )


def rotation(wiring, center, first, ordered, kernel, pilot_scale):
    peers = ordering(wiring, center, first)
    outer = neighbourhood(wiring, center, peers)
    decoder = measure_code(peers, outer, kernel)
    # Compute the predictions without using the optical survey or source energies.
    alphabet = tuple(range(7))
    sectors = [len(list(openings(k, alphabet))) for k in range(3)]
    ledgers = [
        [panel(center, peers, outer, k, bank) for k in range(3)]
        for bank in (alphabet, (0, 4))
    ]
    for ledger, bank in zip(ledgers, (alphabet, (0, 4)), strict=True):
        require(
            ledger[1] == ledger[2]
            and tuple(a - b for a, b in zip(ledger[0], ledger[1], strict=True))
            == gap(bank),
            "Held energy contradicts independent port",
        )
    region = survey(wiring, center, peers)
    for k, (c, m) in enumerate(zip(decoder["records"], region["masks"], strict=True)):
        require(
            pilot_scale ** m["area_in_pilot_units"] == c["full_words"] == sectors[k],
            "Marked area does not carry the pilot alphabet",
        )
        for bank in (alphabet, (0, 4)):
            require(
                len(bank) ** m["area_in_pilot_units"] == len(list(openings(k, bank))),
                "Alternative held code missed",
            )
        submass = sum(n * f for n, f in c["residual_size_histogram"].items())
        require(submass == c["full_words"], "Loss of charge refinement")
    require(sum(sectors) == 105 and sectors == [7, 49, 49], "Changed sharp support")
    return dict(
        center=center,
        priority=peers,
        archived_priority=ordered,
        secondary_witnesses=outer,
        decoder=decoder,
        regional_energies=[
            [list(map(str, read)) for read in ledger] for ledger in ledgers
        ],
        optical=region,
        stock_transfer=transfer(center, peers, outer, region["masks"]),
    )


def experiment(archive=None):
    kernel = read_kernel()
    build, _, digests = collider()
    # One commissioned empty station at a disjoint pilot pair measures the
    # sharp alphabet. The enrollment of this seam never changes in the trials.
    w, _ = release(1, 59, archive)
    require(7 in w["peers"][4][w["enrolled"][4]], "Closed pilot seam")
    (pilot,), _, digest = outside_readers([(4, 7)])
    pilot_scale = len(set(pilot))
    require(pilot_scale == 7 and digest == kernel["digest"], "Unresolved pilot")
    ordinary = calibration(range(7))
    neutral = calibration((0, 4))
    panels = []
    for level, center in [(1, 59), (2, 22)]:
        w, priority = release(level, center, archive)
        for first in range(3 if level == 1 else 1):
            panels.append(rotation(w, center, first, priority, kernel, pilot_scale))
    # Test all three fixed orientation choices and full incident area at 59.
    faces = {
        p["priority"][0]: {
            m["closed"]: m["area_in_pilot_units"] for m in p["optical"]["masks"]
        }
        for p in panels[:3]
    }
    require(
        all(faces[i][j] == (1 if i == j else 2) for i, j in product(faces, repeat=2)),
        "Unequal rotated response",
    )
    # Normalization: each transfer moves unit probability from the two large
    # masks combined to the small mask, with the donors balanced.
    slopes = {i: str(Q(row[57]) - Q(row[58] + row[56], 2)) for i, row in faces.items()}
    require(slopes == {57: "-1", 58: "1/2", 56: "1/2"}, "Sign control")
    broad = [len(list(openings(k, first_only=False))) for k in range(3)]
    require(broad == [13, 49, 49], "Broader repair herald")
    w, _ = release(1, 59, archive)
    base = build(w, observer=59)
    require(
        base.summary()["euler"] == 2
        and list(map(bool, base.enrolled[59])) == [True, True, False],
        "Released enrollment changed",
    )
    return dict(
        release=run.RELEASE,
        manifests=run.MANIFESTS,
        journals=JOURNALS,
        wasm_sha256=kernel["digest"],
        ldc_sha256=digests,
        sharp_pilot=dict(sender=4, receiver=7, readings=pilot, capacity=pilot_scale),
        ordinary=ordinary,
        neutral=neutral,
        panels=panels,
        controls=dict(
            face_slopes_on_transfer_to_57=slopes,
            any_birth_completion_counts=broad,
            full_incident_area_slope=0,
            any_birth_slope_nats=math.log(49 / 13),
            unseen_colour_pilot_classes=Counter(CHARGE),
        ),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="mounted observations directory")
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    text = json.dumps(experiment(args.archive), indent=2) + "\n"
    if args.emit:
        print(text, end="")
    else:
        require(
            text == (HERE / "measurements.json").read_text(), "Aperture replay changed"
        )
        print(
            "Verified 4 optical apertures, 420 stock payloads and both regional calibrations."
        )


if __name__ == "__main__":
    main()
