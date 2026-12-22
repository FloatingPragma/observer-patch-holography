"""Terminal sector records after complete retained comparisons on one icosahedral cell."""

import argparse
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_02.retained_stock import (
    __main__ as handoff,
)
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import (
    loaded_source,
    mass,
    rest,
    source,
)


HERE = Path(__file__).resolve().parent
EDGES = law.LABELLING
SEEDS = (203171, 203173)
SHOTS = 2**18
MAX_COMPARISONS = 8192
STOPS = (1, 12, 60)
VISIBILITY = {"retained": 1.0, "weak": 0.6}
EYE = np.eye(36)
SWAP = EYE.reshape(6, 6, 36).transpose(1, 0, 2).reshape(36, 36)
JOINT = [np.kron(a, b) for a, b in product(law.SECTORS, repeat=2)]


def sign_operator(sign, visibility):
    high = math.sqrt((1 + sign * visibility) / 2)
    low = math.sqrt((1 - sign * visibility) / 2)
    return ((high + low) * EYE + (high - low) * SWAP) / 2


def move_rate(arm):
    if arm == "fresh":
        return 0.0
    eta = VISIBILITY[arm]
    return (1 - math.sqrt(1 - eta**2)) / 2


def sector_dual_check():
    """Use all 36-dimensional local Kraus branches, including both public signs."""
    worst = {}
    for arm, eta in VISIBILITY.items():
        rate = move_rate(arm)
        err = 0.0
        for edge in EDGES:
            # Exercise independent sign settings, including a held non-endpoint
            # contrast. Sector preservation proves the result throughout the range.
            for settings in ((0.0, math.sqrt(2)), (0.71, 0.19)):
                effects = [np.zeros((36, 36), complex) for _ in JOINT]
                for sign, contrast in zip((1, -1), settings, strict=True):
                    comparison = sign_operator(sign, eta)
                    local = law.seam_kraus(edge, contrast)
                    for i, pair in enumerate(law.pair_kraus(local)):
                        composite = pair @ comparison
                        effects[i] += composite.conj().T @ composite
                err = max(
                    err,
                    *(
                        np.max(abs(got - (1 - rate) * f - rate * SWAP @ f @ SWAP))
                        for got, f in zip(effects, JOINT, strict=True)
                    ),
                )
        if err > 5e-13:
            raise ArithmeticError(
                "The full sector effects contradict the transport reduction"
            )
        worst[arm] = float(err)
    return worst


def mask(places):
    return sum(1 << int(p) for p in places)


def transpositions():
    words = np.arange(1 << 12, dtype=np.uint16)
    rows = []
    for a, b in EDGES:
        differ = ((words >> a) ^ (words >> b)) & 1
        rows.append(words ^ (differ * ((1 << a) | (1 << b))))
    return np.array(rows, dtype=np.uint16)


def exact_law(start, steps, rate, swaps):
    p = np.zeros(1 << 12)
    p[start] = 1
    for _ in range(steps):
        p = (1 - rate) * p + rate * p[swaps].mean(axis=0)
    if abs(sum(p) - 1) > 2e-12:
        raise ArithmeticError("Incomplete terminal distribution")
    return p


def run_offers(start, steps, n, rate, swaps, rng):
    """An independent seam and exchange draw per trial and publicly counted offer."""
    words = np.full(n, start, dtype=np.uint16)
    for _ in range(steps):
        edges = rng.integers(len(EDGES), size=n)
        crossed = rng.random(n) < rate
        words = np.where(crossed, swaps[edges, words], words)
    return np.bincount(words, minlength=1 << 12)


def readings(weights, start):
    sites = np.arange(1 << 12)
    return {
        "same_word": weights[start].item(),
        "at_port": [weights[(sites >> j) % 2 == 1].sum().item() for j in range(12)],
        "adjacent": weights[[mask(edge) for edge in EDGES]].sum().item()
        if start.bit_count() == 2
        else None,
    }


def acquire(start, stop, n, arm, swaps, rng, with_receipt=True):
    counts = run_offers(start, stop, n, move_rate(arm), swaps, rng)
    if int(sum(counts)) != n:
        raise ArithmeticError("Missing terminal readout")
    report = {"starts": n, **readings(counts, start)}
    if with_receipt:
        # Every terminal word, including implicit zero counts, is recoverable.
        report["word_counts"] = {int(i): int(counts[i]) for i in counts.nonzero()[0]}
    return report


def fringe(excerpt, contrast, phase, intermediate, arm):
    """Coherent branch transfer on both actual returns, with complete endpoint service."""
    _, raw, *_ = source(excerpt, 1, contrast)
    _, blank, *_ = source(excerpt, 0, contrast)
    marked = np.r_[np.zeros(3), raw]
    empty = np.r_[blank, np.zeros(3)]
    incoming = np.kron(marked, empty)
    sector_a = np.kron(law.SECTORS[1], np.eye(6))
    weights = []
    for first in (1, -1):
        initial = sign_operator(first, 1) @ incoming
        # On the incident marked-at-A component this factor also compensates
        # the negative first sign, up to one globally unobservable sign.
        bias = first * np.exp(1j * (math.pi / 2 + phase))
        field = EYE + (bias - 1) * sector_a
        paths = [initial] if not intermediate else [j @ initial for j in JOINT]
        for second in (1, -1):
            comp = sign_operator(second, VISIBILITY[arm])
            local = law.seam_kraus((1, 0), 0.0 if second == 1 else math.sqrt(2))
            for k in law.pair_kraus(local):
                composite = k @ comp @ field
                weights.append(sum(np.linalg.norm(composite @ v) ** 2 for v in paths))
    weights = np.asarray(weights)
    if abs(weights.sum() - 1) > 5e-13:
        raise ArithmeticError("The phase bank lost a sign or sector outcome")
    return weights / weights.sum()


def original_daughters(rng, emission, roles):
    events = rng.multinomial(SHOTS, emission)
    paths = handoff.instrument.paths()
    deliveries = {}
    for tag, label in zip(roles[:2], handoff.NAMES, strict=True):
        counts = rng.multinomial(events[6 + tag], [p for p, _ in paths.values()])
        joint = sum(n for n, key in zip(counts, paths, strict=True) if all(key[2:]))
        deliveries[label] = (counts.tolist(), int(joint))
    return events.tolist(), deliveries


def laboratory(rng, swaps, excerpt, contrast, raw_word, booked, roles):
    results = {"formation": {}, "single_clock": {}, "daughters": {}, "phase": {}}
    for arm in ("retained", "fresh", "weak"):
        results["formation"][arm] = {}
        for stop in STOPS if arm == "retained" else (12,):
            results["formation"][arm][stop] = acquire(
                raw_word, stop, SHOTS, arm, swaps, rng
            )
    for port in mass.PORTS:
        results["single_clock"][port] = {
            stop: acquire(1 << port, stop, SHOTS, "retained", swaps, rng)
            for stop in STOPS
        }
    for setting, (_, _, emission, _) in booked.items():
        results["daughters"][setting] = {}
        for stop in STOPS:
            events, deliveries = original_daughters(rng, emission, roles)
            banks = {"upper_starts": SHOTS, "original_ten_emissions": events}
            for role, (paths, n) in deliveries.items():
                banks[role] = {
                    "handoff_counts": paths,
                    **acquire(mask((1, 9)), stop, n, "retained", swaps, rng),
                }
            results["daughters"][setting][stop] = banks
    for arm, intermediate, sign in product(VISIBILITY, (False, True), (-1, 1)):
        p = fringe(excerpt, contrast, sign * math.pi / 3, intermediate, arm)
        counts = rng.multinomial(SHOTS, p)
        # First sign, second sign, and sector word 00/01/10/11.
        bank = counts.reshape(2, 2, 4)
        results["phase"][f"{arm}/{int(intermediate)}/{sign}"] = {
            "counts": counts.tolist(),
            "plus": int(bank[:, 0, :].sum()),
            "marker_at_A": int(bank[:, :, 2].sum()),
            "starts": SHOTS,
        }
    return results


def build():
    excerpt, optical, *_ = loaded_source()
    _, booked, roles, _ = handoff.sources()
    raw_word = mask(np.flatnonzero(rest.sphere.first_word(excerpt)))
    swaps = transpositions()
    origins = {"formation": raw_word, "daughters": mask((1, 9)), "single": 1 << 1}
    expected = {}
    for label, start in origins.items():
        expected[label] = {}
        for arm in VISIBILITY:
            expected[label][arm] = {
                t: readings(exact_law(start, t, move_rate(arm), swaps), start)
                for t in STOPS
            }
    hand_path = HERE.parents[1] / "row_03/clock_handoff/results.json"
    original = json.loads(hand_path.read_bytes())
    raw = rest.sphere.EXCERPT
    return {
        "schema": "mv.ow02.native_flight.v1",
        "seeds": SEEDS,
        "shots": SHOTS,
        "candidate_head": "6bf94c39e82f255cdcab6e01a8593a3ba70c69d3",
        "openwave_head": "88bc21747808ac6acca23d35e8f2c2372a4906e5",
        "sha256": {
            str(p.relative_to(HERE.parents[5])): sha256(p.read_bytes()).hexdigest()
            for p in (
                raw,
                hand_path,
                HERE.parent / "retained_stock/results.json",
                Path(handoff.__file__),
                Path(handoff.instrument.__file__),
                Path(law.carrier.__file__),
                Path(law.__file__),
                HERE / "PROTOCOL.md",
                Path(__file__),
            )
        },
        "sector_words": origins,
        "marks": "formation/single sector 1; daughters sector 0",
        "prior_home_clock_rad_per_radar_roundtrip": {
            p: original["labs"][0][p]["original_clock_99"] for p in map(str, mass.PORTS)
        },
        "handoff_order": [[i, j, a, b] for i, j, a, b in handoff.instrument.paths()],
        "emission_order": "no pair x3, subthreshold pair x3, resolved pair x3, refusal",
        "phase_order": "first +/-; second +/-; endpoint sectors 00,01,10,11 (C-order)",
        "family_alpha": 0.01,
        "comparison_cap": MAX_COMPARISONS,
        "hoeffding_half_width_for_n": "sqrt(log(2*8192/0.01)/(2*n))",
        "max_local_effect_residual": sector_dual_check(),
        "exact": expected,
        "labs": {
            name: laboratory(
                np.random.default_rng(seed),
                swaps,
                excerpt,
                optical["contrast"],
                raw_word,
                booked,
                roles,
            )
            for name, seed in zip(("A", "B"), SEEDS, strict=True)
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    output = HERE / "results.json"
    records = json.loads(json.dumps(build()))
    if args.check:
        if json.loads(output.read_text()) != records:
            raise SystemExit("Archived sector records differ from replay")
        print(
            "Reproduced both stations, every native sector outcome and all kick controls."
        )
    else:
        output.write_text(json.dumps(records, indent=1) + "\n")


if __name__ == "__main__":
    main()
