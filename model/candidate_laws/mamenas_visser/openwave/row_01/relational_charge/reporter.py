"""Route a separately marked reporter using the observed relative-hand record."""

import argparse
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from .measure import CODES, HANDS, SEEDS, SIGNS, packet

HERE = Path(__file__).resolve().parent
REPORTER_SEEDS = (740281, 740293)
WIRINGS = ("forward", "inverted", "fixed")


def layout(primary):
    used = set(primary["seam"] + primary["probe_ports"])
    free = sorted(set(range(12)) - used)
    for hub in free:
        neighbors = [p for p in free if tuple(sorted((p, hub))) in law.LABELLING]
        if len(neighbors) >= 2:
            return (hub, *neighbors[:2])
    raise ValueError("two vacant destinations are required")


def recorded_marker(edge):
    initial = np.kron(np.eye(6)[3], np.eye(6)[0])
    swapped = initial.reshape(6, 6).T.ravel()
    bank = []
    for sign in SIGNS:
        part = (initial + sign * swapped) / 2
        operators = law.seam_kraus(edge, math.sqrt(2) if sign < 0 else 0.0)
        for move in (0, 1):
            local = np.kron(operators[1 - move], operators[move]) @ part
            bank.append(float(np.vdot(local, local).real))
    np.testing.assert_allclose(bank, [0.25] * 4, atol=1e-12, rtol=0)
    return np.array(bank) / sum(bank)


def acquire():
    primary = json.loads((HERE / "results.json").read_bytes())
    counts = (HERE / "counts.json").read_bytes()
    if sha256(counts).hexdigest() != primary["raw_sha256"]:
        raise ValueError("wrong detector prefix")
    prefixes = json.loads(counts)
    hub, target, alternate = layout(primary)
    destination = {p: recorded_marker((hub, p)) for p in (target, alternate)}
    out = {}
    for seed, raw_seed in zip(REPORTER_SEEDS, SEEDS, strict=True):
        rng = np.random.default_rng(seed)
        settings = {}
        for wire, hand in product(WIRINGS, HANDS):
            starts = prefixes[str(raw_seed)]["counts"]["native/" + hand]
            bank = []
            for prefix, count in zip(CODES, starts, strict=True):
                parity = prefix[3] * prefix[6]
                opens = wire == "fixed" or (parity > 0) == (wire == "forward")
                address = target if opens else alternate
                stay_minus, move_minus, stay_plus, move_plus = map(
                    int, rng.multinomial(count, destination[address])
                )
                bank.append(
                    [
                        address,
                        stay_minus,
                        move_minus if address == target else 0,
                        move_minus if address == alternate else 0,
                        stay_plus,
                        move_plus if address == target else 0,
                        move_plus if address == alternate else 0,
                    ]
                )
            settings[wire + "/" + hand] = bank
        out[str(seed)] = {"prefix_seed": raw_seed, "counts": settings}
    return packet(
        {
            "prefix_counts_sha256": primary["raw_sha256"],
            "hub_target_alternate": [hub, target, alternate],
            "columns": [
                "booked_neighbor",
                "minus_hub",
                "minus_target",
                "minus_alternate",
                "plus_hub",
                "plus_target",
                "plus_alternate",
            ],
            "meter": "If moved into target, the calibrated target and complement read [2,0] bins. Every other outcome reads [0,2]. One marked unit has two bins.",
            "constant_self_signs": [1, 1],
            "banks": out,
        }
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = acquire()
    target_path = HERE / "reporter_counts.json"
    if args.write:
        target_path.write_text(result)
    elif result != target_path.read_text():
        raise SystemExit("Reporter readings differ from the regenerated experiment")
    print(
        "Three feedback wirings and both returned sector labels reproduced for every prefix."
    )
