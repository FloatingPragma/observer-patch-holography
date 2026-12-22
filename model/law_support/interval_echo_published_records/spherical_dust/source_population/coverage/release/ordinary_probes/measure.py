"""Calibrate native material and collect unconditioned clock, work and arrival records."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from .. import transport
from . import dynamics

HERE = Path(__file__).resolve().parent
SHOTS = 2**48
SEED = 190933
CHI = np.array([1, -1, -1, 1])
WORDS = ["00", "01", "10", "11"]
ARMS = ("dense", "facing", "reversed")


def checked_prob(p):
    p = np.asarray(p, dtype=float)
    assert abs(p.sum() - 1) < 1e-10 and p.min() > -4e-12
    p = np.maximum(p, 0.0)
    return p / p.sum()


def source_process():
    pulse, _ = transport.source.native_apparatus()
    source_file = HERE.parent / "transport.json"
    assert (
        transport.source_banks(pulse)
        == json.loads(source_file.read_bytes())["source_banks"]
    )
    probabilities = {}
    for arm in ("dense", "sparse"):
        w = np.zeros(4)
        for n in range(1, 10):
            transition = (
                np.linalg.matrix_power(pulse[1], n) if arm == "dense" else pulse[n]
            )
            for j, (a, b) in enumerate(transport.WORDS):
                w[j] += pulse[1, 1 - a, 0] * transition[b, 1 - a] / 2 ** min(n, 8)
        probabilities[arm] = checked_prob(w)
    np.testing.assert_allclose(
        probabilities["sparse"] - probabilities["dense"],
        51 / 1024 * CHI,
        atol=3e-13,
        rtol=0,
    )
    return probabilities, sha256(source_file.read_bytes()).hexdigest()


def calibrations(rails, launches, source):
    names = ["empty"] + [f"at{p}" for p in rails] + WORDS
    choices = dict(zip(names, np.eye(9), strict=True))
    for mount, probability in (
        ("dense", source["dense"]),
        ("facing", source["sparse"]),
        ("reversed", source["sparse"][[1, 0, 3, 2]]),
    ):
        choices[mount] = np.r_[np.zeros(5), probability]
    # Draw equiprobably between two ordinary single starts, then add their partner
    # on one in 32 trials. Both initial and final ordinary mixture banks are fresh.
    base = (choices[f"at{launches[0][0]}"] + choices[f"at{launches[3][1]}"]) / 2
    addition = (choices["00"] + choices["11"]) / 2
    choices["ordinary_base"] = base
    choices["ordinary_excess"] = 31 / 32 * base + addition / 32
    return names, choices


def material_energy(car, rails, sharp, kappa):
    edges = sorted({tuple(sorted((u, v))) for u in rails for v in car.neighbours[u]})
    private = [v for v in rails for _ in range(6 - car.degree[v])]
    M = len(edges) + len(private)
    scores = defaultdict(float)
    for a, b in edges:
        unequal = (a in sharp) != (b in sharp)
        if unequal:
            for parity in (0, 1):
                scores[M * (4 * kappa + parity)] += 0.5 / M
        else:
            scores[0] += 1 / M
    for v in private:
        scores[M * 4 * kappa * int(v in sharp)] += 1 / M
    return scores


def work_meter(car, x, sharp, kappa):
    scores = defaultdict(float)
    deg = len(car.neighbours[x])
    assert x not in sharp
    for v in car.neighbours[x]:
        load = 2 * int(v in sharp)
        for before in (0, 1) if load else (0, 0):
            for after in (0, 1):
                scores[deg * (-2 * kappa * load + after - before)] += 0.25 / deg
    return scores


def combine(left, right):
    out = defaultdict(float)
    for a, p in left.items():
        for b, q in right.items():
            out[a * b] += p * q
    return out


def bank(rng, laws, preparations):
    scores = sorted(set().union(*laws))
    matrix = np.array([[law.get(v, 0) for v in scores] for law in laws])
    return dict(
        scores=scores,
        counts={
            name: rng.multinomial(SHOTS, checked_prob(weights @ matrix)).tolist()
            for name, weights in preparations.items()
        },
    )


def checkout_controls():
    """Implement the store/flight splitter and both terminal pointers at service cost eight."""
    h0, h1 = law.local_term_parts()
    contact = expm(-0.5j * np.pi * (h0 + 8 * h1))
    store, port = law.SRC.index((1, 0)), law.SRC.index((0, 1))
    slots = [store, port]
    beam = contact[np.ix_(slots, slots)]
    outside = np.delete(contact[:, slots], slots, axis=0)
    errors = [np.max(abs(outside))]

    # A private n^2 phase at cost eight fixes the release and checkout orientation.
    def phase(t):
        return np.diag([1.0, np.exp(-8j * t)])

    start = phase(np.pi / 16) @ beam @ np.array([1.0, 0.0])
    errors.append(abs(start[0] - start[1]))
    for time, off in ((np.pi / 16, 1.0), (np.pi / 8, -1j)):
        checkout = beam @ phase(time)
        bright = checkout.conj().T @ np.diag([1, 0]) @ checkout
        target = np.array([[1, off], [off.conjugate(), 1]]) / 2
        errors.append(float(np.max(abs(bright - target))))
    assert max(errors) < 9e-14
    return dict(
        service_kappa=8,
        release_private_wait_pi_fraction="1/16",
        x_private_wait_pi_fraction="1/16",
        y_private_wait_pi_fraction="1/8",
        matched_total=1,
        leakage_and_pointer_error=float(max(errors)),
    )


def shifted_timer(t, rng):
    sub = np.ix_([1, 3], [1, 3])
    reduced = law.seam_term(8)[sub]
    wave = expm(-1j * t * reduced)[:, 0]
    z, y = 2 * abs(wave[0]) ** 2 - 1, 2 * (wave[0].conj() * wave[1]).imag
    np.testing.assert_allclose([z, y], [np.cos(t), np.sin(t)], atol=4e-14, rtol=0)
    return [int(rng.binomial(SHOTS, (1 + v) / 2)) for v in (z, y)]


def panel(level, kappa, source):
    car = transport.federation(level)
    digits, launches, _ = transport.launch(car, transport.PairSector(car))
    rails, sensors, table, audits = dynamics.instruments(car, digits, launches, kappa)
    names, preparations = calibrations(rails, launches, source)
    starts = [()] + [(v,) for v in rails] + launches
    active = sorted(set.union(*(set(car.neighbours[v]) for v in rails)) - set(rails))
    rng = np.random.default_rng(SEED + 100 * car.cells + kappa)
    energy = bank(
        rng, [material_energy(car, rails, w, kappa) for w in starts], preparations
    )
    work = {
        v: [work_meter(car, v, w, kappa) for w in starts] for v in set(active + sensors)
    }
    individual = {v: bank(rng, work[v], preparations) for v in sorted(work)}
    a, b = sensors[:2]
    joint_work = bank(
        rng,
        [combine(x, y) for x, y in zip(work[a], work[b], strict=True)],
        preparations,
    )
    disjoint = {}
    for arm in ARMS:
        weighted = []
        for v in (a, b):
            weights = preparations[arm]
            scores = sorted(set().union(*work[v]))
            weighted.append(
                {
                    s: sum(
                        f * law.get(s, 0)
                        for f, law in zip(weights, work[v], strict=True)
                    )
                    for s in scores
                }
            )
        disjoint[arm] = bank(rng, [combine(*weighted)], {"read": [1]})
    readings = {}
    for t in dynamics.TIMES:
        obs, y = {}, {}
        for x in sensors:
            values = table[x][t]
            banks = {}
            matrices = [np.array(m) for m in zip(*values, strict=True)]
            y[x] = matrices[1]
            for name, weights in preparations.items():
                banks[name] = [
                    rng.multinomial(SHOTS, checked_prob(weights @ mat)).tolist()
                    for mat in matrices
                ]
            obs[x] = banks
        pair = {}
        repaired = {}
        same = np.array(
            [
                np.outer(left, right).ravel()
                for left, right in zip(y[a], y[b], strict=True)
            ]
        )
        for name, weights in preparations.items():
            pair[name] = rng.multinomial(SHOTS, checked_prob(weights @ same)).tolist()
            if name in ARMS:
                different = np.outer(weights @ y[a], weights @ y[b]).ravel()
                repaired[name] = rng.multinomial(
                    SHOTS, checked_prob(different)
                ).tolist()
        readings[str(t)] = dict(
            timer=shifted_timer(t, rng), ports=obs, joint_y=pair, independent_y=repaired
        )
    exact = [
        sum(k * v for k, v in material_energy(car, rails, w, kappa).items())
        for w in starts
    ]
    return dict(
        rails=rails,
        sensors=sensors,
        rails_by_word=launches,
        sources=names,
        work_ports=active,
        spectators=car.n - len(rails),
        checks=audits,
        exact_calorimetric_means=exact,
        source_energy=energy,
        work=individual,
        paired_work=joint_work,
        independent_work=disjoint,
        readings=readings,
    )


def run():
    source, digest = source_process()
    checkout = checkout_controls()
    boards = {}
    for level, k in ((1, 8), (0, 8), (1, 0)):
        name = f"{20 * 4**level}/{k}"
        print(f"Measuring independent clocks and free material on {name}", flush=True)
        boards[name] = panel(level, k, source)
    return dict(
        schema=1,
        trials=SHOTS,
        confidence=0.99,
        comparison_budget=200000,
        seed=SEED,
        transport_sha256=digest,
        checkout=checkout,
        panels=boards,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = run()
    dest = HERE / "counts.json"
    if args.write:
        dest.write_text(
            json.dumps(out, separators=(",", ":"), default=lambda x: x.item()) + "\n"
        )
    else:
        canonical = json.loads(json.dumps(out, default=lambda x: x.item()))
        transport.source.exterior_reader.check_archive(
            canonical, json.loads(dest.read_bytes())
        )
    print("Verified all three settings.")
