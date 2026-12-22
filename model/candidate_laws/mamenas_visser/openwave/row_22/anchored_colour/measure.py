"""Original sign and independent pulse observations for two anchored colour pins."""
import argparse
from collections import deque
from fractions import Fraction as F
from functools import lru_cache
import gzip
import hashlib
import json
import math
from pathlib import Path
import random

from model.executable_model import carrier
from . import spectrum as spec

HERE = Path(__file__).resolve().parent
CALIBRATION = HERE.parents[1] / "observer_metrology/mediated_exchange/RESULTS.json"
SHOTS, PULSES, CAP = 2**32, 256, 768
SEEDS = (221759, 221779)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def shortest(board, a, b):
    parents = {a: None}
    queue = deque([a])
    while b not in parents:
        u = queue.popleft()
        for v in sorted(board.neighbours[u]):
            if v not in parents:
                parents[v] = u
                queue.append(v)
    out = [b]
    while out[-1] != a:
        out.append(parents[out[-1]])
    return out[::-1]


def layout():
    source = json.loads(CALIBRATION.read_bytes())["spatial"]["rings"]["20"]
    board = carrier.federation(0)
    hosts, edges = source["hosts"], source["edges"]
    enrolled = set(hosts)
    for e in edges:
        word = [e["data"][0], *e["mediator_out_then_retrace"], e["data"][1]]
        assert all(b in board.neighbours[a] for a, b in zip(word, word[1:]))
        enrolled.update([*e["mediator_out_then_retrace"], *e["hand_seam"], e["reference"]])
    supports = [min(set(board.neighbours[h]) - enrolled) for h in hosts]
    occupied = set(hosts + supports)
    assert len(occupied) == 40
    rung_stations = []
    for host, support in zip(hosts, supports, strict=True):
        local = set(range(12*(host//12), 12*(host//12+1))) - occupied
        med = min(set(board.neighbours[host]) & set(board.neighbours[support]) & local)
        unused = local - {med}
        hand = next((a, b) for a, b in board.seams if a in unused and b in unused)
        rung_stations.append([med, *hand, min(unused-set(hand))])
    return {"data_sites": hosts, "support_sites": supports,
            "support_auxiliary_mediator_hand_A_B_reference": rung_stations,
            "routed_vacancies": [e["mediator_out_then_retrace"] for e in edges],
            "full_carrier_rod_paths": {str(d): shortest(board, hosts[0], hosts[d])
                                       for d in range(1, 11)}}


@lru_cache(maxsize=None)
def interval_meters(n, vector):
    if n == 0:
        return (), (F(0),)
    a = dict(zip(spec.words(n), vector, strict=True))
    norm = sum(x*x for x in vector)
    rungs = tuple(F(sum(x*x for w, x in a.items() if w & (1 << j)), 2*norm)
                  for j in range(n))
    edges = []
    for j in range(n+1):
        if j in (0, n):
            mask = 1 if j == 0 else 1 << (n-1)
            odd = sum((12*a.get(w|mask, 0) - 5*x)**2 for w, x in a.items() if not w & mask)
            # A missing lower word cannot have a present upper word for this trial basis.
            edges.append(F(odd, spec.DEN*norm))
        else:
            mask = 3 << (j-1)
            odd = sum((x-a.get(w^mask, 0))**2 for w, x in a.items()
                      if ((w >> (j-1)) & 3) == 1)
            edges.append(F(odd, 2*norm))
    return rungs, tuple(edges)


def probabilities(vectors, d=None):
    ds = [20] if d is None else [d, 20-d]
    edges, rungs = [], []
    for length in ds:
        n = length-1
        rung, edge = interval_meters(n, tuple(vectors[str(n)]) if n else ())
        rungs.extend([F(25, spec.DEN), *rung])
        edges.extend(edge)
    if len(edges+rungs) != 40:
        raise ValueError("forty priced bonds are required")
    return edges+rungs


def acquired_work(rng, probs, leg_lengths):
    remaining = SHOTS
    outcomes = []
    for i, (p, legs) in enumerate(zip(probs, leg_lengths, strict=True)):
        n = remaining if i == len(probs)-1 else rng.binomialvariate(remaining, 1/(len(probs)-i))
        remaining -= n
        timeout = -math.expm1(legs * math.log1p(-(17/18)**CAP))
        refused = rng.binomialvariate(n, timeout) if legs else 0
        minus = rng.binomialvariate(n-refused, float(p)) if p else 0
        outcomes.append([refused, n-refused-minus, minus])
    return outcomes


def flights(rng, path):
    readings = []
    for _ in range(PULSES):
        total = 0
        completed = 0
        for _ in path[1:]:
            for _ in range(CAP):
                total += 1
                if rng.randrange(18) == 0:
                    completed += 1
                    break
            else:
                break
        readings.append([total, completed])
    return readings


def run():
    vec = json.loads(gzip.decompress((HERE/"vectors.json.gz").read_bytes()))
    bounds, single, pairs = spec.ground_work(vec)
    geom = layout()
    leg_lengths = [len(a) for a in geom["routed_vacancies"]] + [0]*20
    work = {"single": probabilities(vec)}
    work.update((str(d), probabilities(vec, d)) for d in pairs)
    assert sum(work["single"]) == single[1]
    assert all(sum(work[str(d)]) == bound[1] for d, bound in pairs.items())
    for name in ("vacuum", "co_rotated", "supports_parked"):
        work[name] = [F(0)]*40
    sections = {}
    for seed in SEEDS:
        counts = random.Random(seed)
        rod = random.Random(seed+1000)
        sections[str(seed)] = {
            "random_bond_timeout_plus_minus": {k: acquired_work(counts, p, leg_lengths)
                                              for k, p in work.items()},
            "odd_local_plus_minus": [0, SHOTS],
            "rod_total_offers_completed_legs": {d: flights(rod, path)
                                                for d, path in geom["full_carrier_rod_paths"].items()}}
    h = lambda d, s: str(spec.harmonic_distance(d, s))
    return {"design_sha256": digest(HERE/"DESIGN.md"), "integer_vectors_sha256": digest(HERE/"vectors.json.gz"),
            "commissioning_receipt_sha256": digest(CALIBRATION), "geometry": geom,
            "counts_per_random_bond_cohort": SHOTS, "rod_starts": PULSES, "maximum_offers_per_leg": CAP,
            "single_work_bounds": list(map(str, single)), "pair_work_bounds":
                {str(d): list(map(str, b)) for d, b in pairs.items()},
            "interval_work_bounds": {str(n): list(map(str, b)) for n, b in bounds.items()},
            "small_tilt_energy_coefficient": {"single": h(20, 1),
                "co_tilt": {str(d): h(d, 1) for d in range(1, 11)},
                "opposite_tilt": {str(d): h(d, -1) for d in range(1, 11)}},
            "stations": sections}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    target = HERE/"records.json"
    if args.record and target.exists():
        p.error("signed record already exists")
    text = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.record:
        with target.open("x") as f:
            f.write(text)
    elif target.read_text() != text:
        raise SystemExit("record differs")
    print(digest(target))


if __name__ == "__main__":
    main()
