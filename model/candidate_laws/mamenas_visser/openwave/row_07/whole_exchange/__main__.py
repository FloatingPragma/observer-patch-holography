"""Reproduce the count banks for whole-return exchange on a physical cell face."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import source
from model.experiments.mamenas_visser_family_measurements.rest_mass import __main__ as rest
from . import exchange

HERE = Path(__file__).resolve().parent
PORTS = (1, 2, 4, 10)
SEEDS = (712031, 712063)
SHOTS = 2**24
LOG = math.log(2 * 4096 / .01)
ARMS = ("native", "ordinary", "exterior", "recorded_path")
SOURCES = {
    "cell": (rest.sphere.EXCERPT, "3106e8c9b91677100dd03c012d3b5e9b4794a868c495341ffcbc3797093f97a9"),
    "bookings": (rest.HERE / "results.json", "8c3847a614c6e7280f57ca41553880ffbe2c9237e6a8fecd30403e2db721111f"),
}


def load_sources():
    for path, digest in SOURCES.values():
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Source differs at {path.name}")
    excerpt = json.loads(SOURCES["cell"][0].read_bytes())
    raw = json.loads(SOURCES["bookings"][0].read_bytes())
    bank = raw["bookings"]["64"]
    aa, bb, ab = bank["minus_aa_bb_ab"]
    contrast = math.sqrt((4 * ab - 2 * aa - 2 * bb) / bank["shots"])
    if raw["source_sha256"] != SOURCES["cell"][1] or contrast != bank["contrast"]:
        raise ValueError("Optical source and stock disagree")
    return excerpt, contrast, raw["clock_bits"]


def count(rng, keep, probability):
    if not -1e-11 <= probability <= 1 + 1e-11:
        raise ValueError("Detector probability outside unit interval")
    p = float(np.clip(probability, 0, 1))
    accepted = rng.binomial(SHOTS, keep)
    hits = rng.binomial(accepted, p)
    return [int(hits), int(accepted - hits), int(SHOTS - accepted)]


def interval(bank, signed=False):
    a, b, refused = bank
    n = a + b
    if n + refused != SHOTS or n == 0:
        raise ValueError("Missing original launches or empty accepted sample")
    radius = math.sqrt(LOG / (2 * n))
    lo, hi = max(0., a / n - radius), min(1., a / n + radius)
    if signed:
        lo, hi = 2 * lo - 1, 2 * hi - 1
    return [math.floor(lo * 1e8) / 1e8, math.ceil(hi * 1e8) / 1e8]


def records(rng, keep, pulses, edges, arm):
    direct, stages = exchange.routing(pulses, edges, arm)
    last = stages[-1]
    inputs = exchange.sources()
    result = {
        "itinerary": [count(rng, keep, p) for p in
                      exchange.route_probabilities(stages, edges, inputs["two_identical"])],
        "bell": {}, "fringes": {},
    }
    tagged = last @ exchange.bells()
    for name in ("home", "crossed"):
        both_pass = exchange.double_bell_probability(tagged, crossed=name == "crossed")
        result["bell"][name] = count(rng, keep, both_pass)
    for source_name, prepared in inputs.items():
        result["fringes"][source_name] = []
        for repetitions in (1, 2):
            value = exchange.visibility(np.linalg.matrix_power(direct, repetitions),
                                        np.linalg.matrix_power(last, repetitions), prepared,
                                        recorded=arm == "recorded_path")
            x, y = [count(rng, keep, (1 + q) / 2) for q in (value.real, value.imag)]
            result["fringes"][source_name].append({"X": x, "Y": y})
    return result


def timed(lab_word):
    accepted_at = np.flatnonzero(lab_word) + 1
    return {str(n): int(accepted_at[n - 1]) for n in (1, 2, 3, 6)}


def summary(labs):
    out = {}
    for arm in ARMS:
        groups = {}
        for station in labs:
            for item in station["sources"]:
                for direction in item["routes"].values():
                    data = direction[arm]
                    readings = {
                        **{f"occupancy_after_{i}": (bank, False)
                           for i, bank in enumerate(data["itinerary"], start=1)},
                        **{label + "_bell": (bank, False) for label, bank in data["bell"].items()},
                        **{f"{name}_{i}_{axis}": (bank, True)
                           for name, pair in data["fringes"].items()
                           for i, xy in enumerate(pair, start=1) for axis, bank in xy.items()},
                    }
                    for label, (bank, signed) in readings.items():
                        groups.setdefault(label, []).append(interval(bank, signed))
        out[arm] = {label: [min(i[0] for i in group), max(i[1] for i in group)]
                    for label, group in groups.items()}
    return out


def run():
    excerpt, contrast, clocks = load_sources()
    labs = []
    for seed, word in zip(SEEDS, clocks, strict=True):
        rng = np.random.default_rng(seed)
        enrolled = []
        for p in PORTS:
            _, raw, modes, _, _ = source(excerpt, p, contrast)
            sector = rest.sphere.first_word(excerpt)[p]
            keep = float(abs(np.vdot(modes[:, 1], raw))**4)
            sites = exchange.face(p)
            edges = exchange.LOCAL_EDGES
            pulses = {edge: exchange.local_pulse(sites, edge, modes, sector, contrast) for edge in edges}
            directions = {}
            for label, order in (("forward", edges), ("reverse", edges[::-1])):
                directions[label] = {arm: records(rng, keep, pulses, order, arm) for arm in ARMS}
            enrolled.append({"source_port": p, "sector": sector, "triangle": list(sites), "routes": directions})
        labs.append({"seed": seed, "offered_slots_for_accepted": timed(word), "sources": enrolled})
    return {"schema": "mv.openwave.07.whole-exchange.v1", "shots_per_setting": SHOTS,
            "source_digests": {name: v[1] for name, v in SOURCES.items()},
            "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
            "posted_contrast": contrast, "confidence": .99, "labs": labs, "summary": summary(labs)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = run()
    target = HERE / "results.json"
    if args.check:
        if json.loads(target.read_bytes()) != result:
            raise SystemExit("Whole-return counts differ from replay")
    else:
        target.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    print("Reproduced 1,088 original-pair detector banks on four sources and both triangle routes.")


if __name__ == "__main__":
    main()

