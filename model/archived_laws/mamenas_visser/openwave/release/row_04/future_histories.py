"""Future matched-history and independent-history release, with explicit first-record creation."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_04.independent_release.channel import EDGES
from model.candidate_laws.mamenas_visser.openwave.row_04.independent_release.flight import (
    book, is_active, prepare, step,
)


STOPS = (37, 150, 300)
SHOTS = 2**16
ARM_NAMES = ("shared", "separate", "erasure")
SCHEMA = "mv.ow04.history_comparison.v2"
HELD_SEEDS = (54012041, 54012042)
DEV_SEEDS = (909001, 909002)
THRESHOLD = 5 / 6
# One extra launch scan per lot. The same maximum family also covers development.
BANKS = 2 * len(EDGES) * (1 + len(STOPS) * len(ARM_NAMES)) * 12
RADIUS = math.sqrt(math.log(2 * BANKS / .01) / (2 * SHOTS))


def propagate(sites, appointments, comparisons):
    erased = sites.copy()
    panels = {}
    tape = []
    for visit in range(1, STOPS[-1] + 1):
        slot = int(appointments.integers(len(EDGES)))
        edge = EDGES[slot]
        signs = book(sites[edge[0]], sites[edge[1]], comparisons)
        tape.append([slot, signs])
        step(sites, edge, is_active(signs), "native")
        step(erased, edge, is_active(signs), "sector_erasure")
        if visit in STOPS:
            panels[visit] = sites.copy(), erased.copy()
    return panels, tape


def read(a, b, rng):
    plus = (1 + np.einsum("pij,pji->p", a, b).real) / 2
    if np.any(plus < -1e-12) or np.any(plus > 1 + 1e-12):
        raise ArithmeticError("two-copy read is outside the probability range")
    probabilities = np.clip(plus, 0, 1)
    counts = rng.binomial(SHOTS, probabilities)
    high = np.flatnonzero(counts / SHOTS - RADIUS > THRESHOLD)
    low = np.count_nonzero(counts / SHOTS + RADIUS < THRESHOLD)
    decoded = int(high[0]) if len(high) == 1 and low == 11 else None
    return {"calculated_plus": probabilities.round(12).tolist(),
            "plus": counts.tolist(), "decoded": decoded}


def study(seeds, number):
    labs = []
    for seed in seeds:
        streams = np.random.SeedSequence(seed).spawn(len(EDGES) + 1)
        order = np.random.default_rng(streams[0]).permutation(len(EDGES))[:number]
        flights = []
        for lot, slot in enumerate(order):
            edge = EDGES[slot]
            initial, _ = prepare(edge)
            address_a, sign_a, address_b, sign_b, meter = (
                np.random.default_rng(s) for s in streams[lot+1].spawn(5))
            launch = read(initial, initial, meter)
            first, a = propagate(initial.copy(), address_a, sign_a)
            second, b = propagate(initial.copy(), address_b, sign_b)
            panels = []
            for n in STOPS:
                live, erased = first[n]
                pairs = ((live, live), (live, second[n][0]), (erased, erased))
                readings = {arm: read(x, y, meter) for arm, (x, y) in zip(ARM_NAMES, pairs, strict=True)}
                panels.append({"bookings": n, "readings": readings})
            flights.append({"source": list(edge), "launch": launch,
                            "first_tape": a, "second_tape": b, "panels": panels})
        labs.append({"seed": seed, "flights": flights})
    return {"schema": SCHEMA, "shots_per_port": SHOTS,
            "counting_family": BANKS, "radius": RADIUS, "labs": labs}


def home_verdict(reading, src):
    if reading["decoded"] == src:
        return "resolved"
    rates = np.asarray(reading["plus"]) / SHOTS
    if rates[src] + RADIUS < THRESHOLD or np.any(np.delete(rates, src) - RADIUS > THRESHOLD):
        return "contradicted"
    return "inconclusive"


def erased_verdict(reading, source_contacted):
    if not source_contacted:
        return "unexposed"
    rates = np.asarray(reading["plus"]) / SHOTS
    if np.all(rates + RADIUS < THRESHOLD):
        return "resolved"
    if np.any(rates - RADIUS > THRESHOLD):
        return "contradicted"
    return "inconclusive"


def calculated_home_verdict(reading, src):
    p = np.asarray(reading["calculated_plus"])
    other = np.delete(p, src)
    # Wider than half a unit of the recorded 12-place probability precision.
    tolerance = 1e-10
    if p[src] > THRESHOLD + tolerance and np.all(other < THRESHOLD - tolerance):
        return "resolved"
    if p[src] < THRESHOLD - tolerance or np.any(other > THRESHOLD + tolerance):
        return "contradicted"
    return "inconclusive"


def decision(study):
    by_lab = []
    for lab in study["labs"]:
        statuses = ("resolved", "contradicted", "inconclusive")
        launch = dict.fromkeys(statuses, 0)
        shared = dict.fromkeys(statuses, 0)
        erasure = dict.fromkeys((*statuses, "unexposed"), 0)
        separate = dict.fromkeys(statuses, 0)
        separate_law = dict.fromkeys(statuses, 0)
        confirmed_witnesses = 0
        for lot in lab["flights"]:
            src = lot["source"][0]
            launch[home_verdict(lot["launch"], src)] += 1
            for panel in lot["panels"]:
                arms = panel["readings"]
                shared[home_verdict(arms["shared"], src)] += 1
                if panel["bookings"] == STOPS[-1]:
                    contacted = any(src in EDGES[i] for i, _ in lot["first_tape"][:STOPS[-1]])
                    erasure[erased_verdict(arms["erasure"], contacted)] += 1
                    counted = home_verdict(arms["separate"], src)
                    computed = calculated_home_verdict(arms["separate"], src)
                    separate[counted] += 1
                    separate_law[computed] += 1
                    confirmed_witnesses += int(counted == computed == "contradicted")
        by_lab.append({"launch": launch, "shared": shared, "erasure_at_300": erasure,
                       "separate_at_300": separate, "separate_calculated_at_300": separate_law,
                       "separate_witnesses_with_resolved_reader": confirmed_witnesses})
    return by_lab


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    flags = parser.add_mutually_exclusive_group(required=True)
    flags.add_argument("--development", action="store_true")
    flags.add_argument("--first-record", type=Path)
    flags.add_argument("--check", type=Path)
    args = parser.parse_args()
    if args.first_record and args.first_record.exists():
        parser.error("first-record destination already exists")
    if args.first_record and not args.first_record.parent.is_dir():
        parser.error("first-record destination directory is missing")
    previous = None
    if args.check:
        if not args.check.is_file():
            parser.error("the recorded file for replay is missing")
        try:
            previous = json.loads(args.check.read_text(encoding="utf-8"))
        except (OSError, ValueError) as error:
            parser.error(f"cannot read the recorded JSON: {error}")
        if not isinstance(previous, dict) or previous.get("schema") != SCHEMA:
            parser.error("the file is not a record from this history protocol")
        banks = previous.get("labs")
        if not isinstance(banks, list) or len(banks) != len(HELD_SEEDS):
            parser.error("the recorded laboratory banks are missing")
        for bank, seed in zip(banks, HELD_SEEDS, strict=True):
            if (not isinstance(bank, dict) or bank.get("seed") != seed
                    or not isinstance(bank.get("flights"), list) or len(bank["flights"]) != len(EDGES)):
                parser.error("the recorded seed or orientation bank is incomplete")
    result = study(DEV_SEEDS, 3) if args.development else study(HELD_SEEDS, 60)
    rows = decision(result)
    result["decisions"] = rows
    if all(row["separate_witnesses_with_resolved_reader"] for row in rows):
        transfer = "counterexample_to_independent_history_transfer_resolved_in_both_labs"
    else:
        transfer = "inconclusive_for_the_two_lab_counterexample_gate"
    result["separate_history_decision"] = transfer
    if args.first_record:
        with args.first_record.open("x", encoding="utf-8") as out:
            json.dump(result, out, separators=(",", ":"), allow_nan=False)
            out.write("\n")
    if args.check and previous != result:
        raise SystemExit("historical source or counts differ")
    print(json.dumps({"labs": rows, "separate_history_decision": transfer}, indent=2))
    gates = ("launch", "shared", "erasure_at_300")
    if any(n for row in rows for gate in gates for outcome, n in row[gate].items() if outcome != "resolved"):
        raise SystemExit("one or more launch, shared-release or erasure comparisons did not resolve as required")


if __name__ == "__main__":
    main()
