"""Write a field with one returning colour and weigh its changes at the traversed gates."""

import argparse
from collections import defaultdict, deque
from cmath import exp
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
import json
from math import asin, ceil, floor, log, sin, sqrt
from pathlib import Path
import subprocess

import numpy as np

from ...row_04.phase_domain import APERTURE_SHA256
from ...row_04.released_phase import HERE as PHASE
from ...row_12.flux_period.measure import COLOUR_PATH, rims

HERE = Path(__file__).resolve().parent
RIM = rims.TARGET
PATH = (RIM[-1], *RIM[:-1])
# A shortest simple bypass of one interior bond, anchored at TARGET[4].
HEXAGON = [RIM[4], RIM[5], 1557804867, 1557804865, 1557804674, 1557804675]
LOOPS = {"rim": RIM, "hexagon": HEXAGON, "reference": rims.REFERENCE}
ACCESS = {"rim": COLOUR_PATH, "hexagon": COLOUR_PATH + RIM[1:5], "reference": COLOUR_PATH[:-1]}
SHOTS = 2**28
SCALE = 10**9


def bounds(values):
    return [floor(min(values) * SCALE), ceil(max(values) * SCALE)]


def walk(family, flux):
    """A forward circuit of the positive colour writes minus one oriented third."""
    access = ACCESS[family]
    circuit = [*LOOPS[family], access[-1]]
    if flux > 0:
        circuit.reverse()
    return access + circuit[1:] * abs(flux) + access[-2::-1]


def input_chart():
    chart = rims.load_chart()
    branch = next(limb for limb in rims.prepare(chart, False) if limb.left_at_birth == 5)
    raw = (PHASE / "phase-aperture.json").read_bytes()
    assert sha256(raw).hexdigest() == APERTURE_SHA256
    aperture = json.loads(raw)
    manifest = HERE.parents[2] / "runs/level202-r7904/manifest.json"
    assert sha256(manifest.read_bytes()).hexdigest() == aperture["manifest_sha256"] == rims.MANIFEST
    gates = {tuple(row[:2]): row[2:] for row in aperture["gateways"]}
    edges = sorted(set(chart.edges) | {tuple(sorted(e)) for e in rims.enrolled_edges()}
                   | {tuple(sorted(e)) for e in rims.loop(HEXAGON)})
    for edge in edges:
        rank, first, second, flux = gates[edge]
        assert rank and (first >> 4) == (second >> 4) < 3 and flux is not None
        assert second == (first & 240) | ((first & 3) << 2) | ((first >> 2) & 3)
    labels = dict.fromkeys((v for edge in edges for v in edge), 0) | branch.stocks
    fields = {e: branch.field.read(*e) if e in chart.edges else Fraction() for e in edges}
    native = json.loads((HERE.parent / "agreed_records/receipt.json").read_bytes())
    return {
        "wasm_sha256": native["wasm_sha256"],
        "reader_sha256": native["collider_electric_reader_sha256"],
        "stocks": sorted(labels.items()),
        "edges": [[*e, v.numerator, v.denominator] for e, v in fields.items()],
    }, fields


def access_path(edges, home, destination, avoid=None):
    graph = defaultdict(set)
    for a, b in edges:
        graph[a].add(b)
        graph[b].add(a)
    previous = {home: None}
    queue = deque([home])
    while queue and destination not in previous:
        v = queue.popleft()
        for u in sorted(graph[v]):
            if u != avoid and u not in previous:
                previous[u] = v
                queue.append(u)
    route = [destination]
    while previous[route[-1]] is not None:
        route.append(previous[route[-1]])
    assert route[-1] == home and avoid not in route
    return list(reversed(route))


def dressed_bookings(edges):
    """Redress a translated contiguous target while preserving its unknown stock word."""
    cases = {}
    for family in ("rim", "hexagon"):
        loop = LOOPS[family]
        for start in range(3):
            occupied = PATH[start:start + 8]
            b = next(p for p in loop if p not in occupied and p != RIM[0]
                     and (family == "rim" or p not in PATH))
            i = (loop.index(b) - 1) % len(loop)
            around = loop[i:] + loop[:i]
            home = COLOUR_PATH[0]
            access = list(pairwise(access_path(edges, home, around[0], avoid=b)))
            # A full turn permutes spectator positions 1..n-1. Undo that
            # permutation without using the closing gate, then undo the ingress.
            swaps = [*access, *rims.loop(around), *pairwise(around[:0:-1]),
                     *((v, u) for u, v in reversed(access))]
            cases[f"{family}/{start}"] = {
                "writer": home, "vacancy": b, "support": list(occupied),
                "circuit": around, "swaps": swaps,
            }
    return cases


def bank(label, chance):
    seed = int.from_bytes(sha256(("ow26-returning-colour/" + label).encode()).digest()[:16], "big")
    return int(np.random.default_rng(seed).binomial(SHOTS, chance))


def acquire(collider):
    source, initial = input_chart()
    settings = [(family, f) for family in LOOPS for f in (-2, -1, 0, 1, 2)]
    walks = {f"{family}/{f}": walk(family, f) for family, f in settings}
    source["walks"] = walks
    source["bookings"] = dressed_bookings(initial)
    source["target_path"] = list(PATH)
    process = subprocess.run(
        ["node", str(HERE / "source.mjs"), str(collider)],
        input=json.dumps(source), capture_output=True, text=True,
    )
    if process.returncode:
        raise RuntimeError(process.stderr)
    replay = json.loads(process.stdout)
    acquired = replay["readings"]
    banks = 1 + sum(len(route) - 1 for route in walks.values())
    radius = sqrt(log(2 * banks / 0.01) / (2 * SHOTS))
    clock = bank("neutral-dimer", sin(0.5)**2)
    times = [2 * asin(sqrt(clock / SHOTS + sign * radius)) for sign in (-1, 1)]
    panels = {}
    for family, flux in settings:
        name = f"{family}/{flux}"
        gates = rims.loop(LOOPS[family])
        shifts = {tuple(sorted((a, b))): (flux if a < b else -flux) for a, b in gates}
        final = dict(zip(initial, map(Fraction, acquired[name]["final"]), strict=True))
        assert all(final[e] - before == shifts.get(e, 0) for e, before in initial.items())
        before_work = sum(x*x for x in initial.values()) / 18
        deposited = sum(x*x for x in final.values()) / 18 - before_work
        measured = [0.0, 0.0]
        counts = []
        from_hops = Fraction()
        for i, (pre, post) in enumerate(acquired[name]["swaps"]):
            e0, e1 = Fraction(pre)**2 / 18, Fraction(post)**2 / 18
            from_hops += e1 - e0
            # A quarter swap and symmetric word analyser on a distinct copy.
            # Only the local electric term distinguishes the two dwell arms.
            chance = abs((exp(-1j*float(e0)) + 1j*exp(-1j*float(e1))) / 2)**2
            n = bank(f"{name}/{i}", chance)
            counts.append(n)
            # Native flux envelope bounds the relative phase on the first arc.
            assert abs(float(e1 - e0)) * max(times) < 1.5
            angles = [asin(2*(n / SHOTS + sign*radius) - 1) for sign in (-1, 1)]
            band = [a/t for a in angles for t in times]
            measured[0] += min(band)
            measured[1] += max(band)
        assert from_hops == deposited and measured[0] <= float(deposited) <= measured[1]
        target = []
        for a, b in rims.loop(list(PATH)):
            edge = tuple(sorted((a, b)))
            assert initial[edge] == 0
            target.append(int(final[edge] * (1 if a < b else -1)))
        panels[name] = {
            "target_oriented_thirds": target,
            "deposited_electric_work": str(deposited),
            "work_interval_billionths": bounds(measured),
            "symmetric_clicks_in_walk_order": counts,
        }
    return {
        "release": "20261203-electric-seams-v1",
        "run": "level202-r7904",
        "manifest_sha256": rims.MANIFEST,
        "aperture_sha256": APERTURE_SHA256,
        "collider_wasm_sha256": source["wasm_sha256"],
        "collider_reader_sha256": source["reader_sha256"],
        "access_routes": ACCESS,
        "closed_circuits": LOOPS,
        "target_path": list(PATH),
        "source_loop_initial_oriented_thirds": {
            k: [str(initial[tuple(sorted((a, b)))] * (1 if a < b else -1))
                for a, b in rims.loop(loop)] for k, loop in LOOPS.items()
        },
        "copies_per_bank": SHOTS,
        "joint_99_percent_bank_count": banks,
        "neutral_dimer_owners": rims.REFERENCE[:2],
        "neutral_dimer_clicks": clock,
        "dwell_interval_billionths": bounds(times),
        "post_load_circulation": {
            key: {"known_vacancy": item["vacancy"], "exchanges_one_way": len(item["swaps"]),
                  "native_referenced_word_branches": replay["restoration"][key]}
            for key, item in source["bookings"].items()
        },
        "panels": panels,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--collider", type=Path, required=True)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = acquire(args.collider)
    receipt = HERE / "source.json"
    if args.write:
        receipt.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    elif result != json.loads(receipt.read_bytes()):
        raise ValueError("Source replay differs from the deposited readings")
