"""Read actual repair operators, contract the joint stock, then draw original-start receipts."""

import argparse
from functools import cache
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / "Lean/lean-toolchain").exists())
sys.path[:0] = [str(HERE), str(ROOT)]
import law  # noqa: E402
from model.candidate_laws.mamenas_visser import candidate  # noqa: E402
from model.executable_model import carrier  # noqa: E402
from model.experiments.mamenas_visser_formation.reference import operators  # noqa: E402
from model.candidate_laws.mamenas_visser.openwave.row_30.native_record.routing import (  # noqa: E402
    owner_ring,
)

PRECISION = (19764103, 19764137)
SWAP = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
NATIVE = sum(operators(0, 5, 1))[:3, :3]
AXIS = Rotation.from_matrix(NATIVE.real).as_rotvec()
_, RAYS = np.linalg.eigh(1j * candidate.hat(AXIS / np.linalg.norm(AXIS)))
FRAME = np.vstack((RAYS, np.zeros((3, 3))))
DOUBLE = np.kron(FRAME, FRAME)


def fingerprint(path):
    return sha256(path.read_bytes()).hexdigest()


def full(cfg):
    path = cfg["route"]
    edges = list(zip(path[1:], path[2:]))
    turns = [sum(operators(a % 12, b % 12, 1))[:3, :3] for a, b in edges]

    @cache
    def channel(active, returned):
        result = np.eye(9)
        for w in turns + turns[::-1] if returned else []:
            one = ((1 - active) * np.eye(9) + active * np.kron(w, w.conj())) / 2
            power = np.eye(9)
            terms = np.zeros((9, 9), complex)
            for _ in range(law.TIMEOUT):
                power = power @ one
                terms += power
            result = terms @ result / (1 - 2**-law.TIMEOUT)
        return result

    def probs(state, active, returned):
        arrived = (channel(active, returned) @ state.reshape(9)).reshape(3, 3)
        return np.diag(RAYS.conj().T @ arrived @ RAYS).real

    @cache
    def material(arm, returned, first, erased):
        if erased:
            marginal = np.array([1 / 3, 1 / 2, 1 / 6])
            initial = (RAYS * marginal) @ RAYS.conj().T
            return np.outer(
                marginal, probs(initial, (1 - (1 - 7 / 18) / 8) / 2, returned)
            )
        out = np.zeros((3, 3))
        for weight, (i, j) in zip(law.WEIGHTS[arm], law.WORDS):
            source = np.kron(FRAME[:, i], FRAME[:, j])
            projected = (np.eye(36) + first * SWAP) @ source / 2
            for setting in (0, 1):
                w = sum(operators(0, 5, setting))
                state = (np.kron(w, w) @ projected).reshape(6, 6)
                reference = np.outer(projected, projected.conj())
                assert (
                    np.max(
                        abs(np.outer(state.ravel(), state.ravel().conj()) - reference)
                    )
                    < 3e-15
                )
            for a in range(3):
                conditional = (FRAME[:, a].conj() @ state)[:3]
                density = np.outer(conditional, conditional.conj())
                out[a] += (
                    weight / 72 * probs(density, 0.5 if i == j else 15 / 32, returned)
                )
        return out

    return material


def contact(a, b, enabled):
    if not enabled:
        return {(1, a, b): 1.0}
    stock = np.kron(FRAME[:, a], FRAME[:, b])
    out = {}
    for sign in (-1, 1):
        projection = (np.eye(36) + sign * SWAP) @ stock / 2
        for setting in (0, 1):
            w = sum(operators(0, 5, setting))
            amplitude = DOUBLE.conj().T @ np.kron(w, w) @ projection
            p = (abs(amplitude) ** 2).reshape(3, 3)
            truth = law.all_events(
                [[int((i, j) == (a, b)) for j in range(3)] for i in range(3)]
            )
            for c, d in product(range(3), repeat=2):
                assert abs(p[c, d] - truth.get((a, b, sign, c, d), 0)) < 3e-15
                if p[c, d] > 1e-16:
                    out[sign, c, d] = float(p[c, d])
    return out


@cache
def pointer(change, clock=False):
    """Entry and exit multiply the ring position wave by opposite phases.

    The terminal observer Fourier-analyzes the actual five-address amplitude.
    A separate 32-tick analyzer resolves the kinetic phase on parallel stocks.
    """
    x = np.arange(5)
    phi = np.exp(2j * np.pi * x * change / 5) / math.sqrt(5)
    amplitude = np.fft.fft(phi, norm="ortho")
    if not clock:
        return {
            k: float(abs(amplitude[k % 5]) ** 2)
            for k in range(-2, 3)
            if abs(amplitude[k % 5]) > 1e-12
        }
    t = np.arange(32)
    p = np.zeros(32)
    for k in range(-2, 3):
        hand = np.exp(2j * np.pi * t * (k * k) / 32) / math.sqrt(32)
        p += abs(amplitude[k % 5]) ** 2 * abs(np.fft.fft(hand, norm="ortho")) ** 2
    return {k: float(pk) for k, pk in enumerate(p) if pk > 1e-16}


def draw(rng, n, probabilities):
    p = np.maximum(probabilities, 0)
    assert abs(p.sum() - 1) < 1e-10
    return [int(x) for x in rng.multinomial(n, p / p.sum())]


@cache
def scatter(a, b, enabled):
    return contact(a, b, enabled)


def terminal(rng, n, arm, variable, cfg, material):
    returned = variable != "local"
    erased = variable == "erased"
    gain = -1 if variable == "reversed" else 0 if variable == "uncoupled" else 1
    passes = 2 * (len(cfg["route"]) - 2) if returned else 0
    one = 1 - 2**-law.TIMEOUT
    enroll = draw(rng, n, [one**j * (1 - one) for j in range(passes)] + [one**passes])
    events = []
    probs = []
    for first in (0,) if erased else (-1, 1):
        tab = material(arm, returned, first, erased)
        expected = law.source_table(cfg, arm, returned, erased, first)
        assert np.max(abs(tab - expected)) < 2e-14
        for a, b in product(range(3), repeat=2):
            for (sign, c, d), p in scatter(a, b, variable != "hold").items():
                for left_mark, pl in pointer(gain * (c - a)).items():
                    for r, pr in pointer(gain * (d - b)).items():
                        events.append([first, a, b, sign, c, d, left_mark, r])
                        probs.append(float(tab[a, b]) * p * pl * pr)
    impulse = draw(rng, enroll[-1], probs)
    # Independent cohort, including its own timeout and both material records.
    kinetic_enroll = draw(
        rng, n, [one**j * (1 - one) for j in range(passes)] + [one**passes]
    )
    energy_probs = []
    energy_events = []
    for event, p in zip(events, probs):
        first, a, b, sign, c, d, _, _ = event
        for e, pe in pointer(gain * (c - a), True).items():
            for f, pf in pointer(gain * (d - b), True).items():
                energy_events.append([first, a, b, sign, c, d, e, f])
                energy_probs.append(p * pe * pf)
    energy = draw(rng, kinetic_enroll[-1], energy_probs)
    return dict(
        n=n,
        timeout=enroll[:-1],
        independent_clock_timeout=kinetic_enroll[:-1],
        impulse=[ev + [v] for ev, v in zip(events, impulse) if v],
        independent_clock=[ev + [v] for ev, v in zip(energy_events, energy) if v],
    )


@cache
def spatial(mode, direction):
    # Project each end of the actual unlike-sector retained branch. Both local
    # readers report which stock is at their own address.
    q = np.eye(3)[:, 1] if mode == "ordinary" else np.array([1 / 3, 1 / 2, 1 / 6])
    marked = FRAME @ np.diag(q) @ FRAME.conj().T
    opposite = np.zeros((6, 6), complex)
    opposite[3:, 3:] = np.diag([2 / 3, 1 / 6, 1 / 6])
    state = np.kron(marked, opposite) if direction == 1 else np.kron(opposite, marked)
    response = {}
    for sign in (-1, 1):
        projector = (np.eye(36) + sign * SWAP) / 2
        for setting in (0, 1):
            w = sum(operators(5, 4, setting))
            k = np.kron(w, w) @ projector
            post = np.diag(k @ state @ k.conj().T).real.reshape(6, 6)
            for left, right in product(range(2), repeat=2):
                prob = post[3 * left : 3 * left + 3, 3 * right : 3 * right + 3].sum()
                if left == right:
                    assert abs(prob) < 1e-14
                    continue
                tag_shift = right if direction == -1 else left
                # Inputs were (host,tag) on the reverse orientation.
                delta = direction * tag_shift
                assert abs(prob - 0.25) < 3e-15
                response[sign, delta, -delta] = float(prob)
    return response


def standard(rng, n):
    counts = {}
    for a, b in product(range(3), repeat=2):
        ev, q = zip(*scatter(a, b, True).items())
        counts[f"{a}{b}"] = [list(e) + [v] for e, v in zip(ev, draw(rng, n, q)) if v]
    hands = {}
    for m in (-1, 1):
        relative = RAYS[:, m + 1].conj() @ NATIVE @ RAYS[:, m + 1]
        hands[str(m)] = [
            draw(rng, n, [p, 1 - p])
            for p in ((1 + relative.real) / 2, (1 + relative.imag) / 2)
        ]
    scales = {}
    for k in range(-2, 3):
        for clock in (False, True):
            read = pointer(k, clock)
            scales[f"{k}/{int(clock)}"] = [
                [v, c] for v, c in zip(read, draw(rng, n, list(read.values())))
            ]
    # With two opposite-sector stocks AB+/- and stay/move each have mass 1/4.
    # Distinct independent incident pairs in the counterstream control both contribute.
    motion = {}
    for mode in ("low", "high", "ordinary", "hold", "opposed"):
        if mode == "hold":
            motion[mode] = [[1, 0, 0, 0, n]]
            continue
        streams = (1, -1) if mode == "opposed" else (1,)
        motion[mode] = []
        for direction in streams:
            response = spatial(mode, direction)
            motion[mode] += [
                [direction, *evt, c]
                for evt, c in zip(response, draw(rng, n, list(response.values())))
            ]
    return dict(
        n=n,
        contacts=counts,
        signed_ramsey=hands,
        ring_and_clock=scales,
        physical_crossings=motion,
    )


def dump(path, data, write):
    raw = (json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if write:
        path.write_bytes(raw)
    else:
        assert raw == path.read_bytes(), path


def main(write):
    prior = HERE.parent / "tagged_volume/instrument.json"
    cfg = json.loads(prior.read_bytes())
    board = carrier.federation(0)
    relevant = [
        HERE / "DESIGN.md",
        HERE / "PRECISION.md",
        prior,
        HERE.parent / "tagged_volume/results.json",
        HERE.parent / "tagged_volume/PROOF.md",
        HERE.parent / "paid_shells/results.json",
        HERE / "law.py",
        HERE / "acquire.py",
        Path(candidate.__file__),
        Path(carrier.__file__),
        Path(operators.__wrapped__.__code__.co_filename),
        Path(owner_ring.__code__.co_filename),
        ROOT / "model/executable_model/carriers/FEDERATION_LEVEL0.npz",
    ]
    assert (
        fingerprint(relevant[0])
        == "0253027aebdd3cadbe164dc5615399688b640cca4b6a45078b6b56b01b7d5a1b"
    )
    instrument = dict(
        schema="oph.mv.ow19.stress-balance.v1",
        route=cfg["route"],
        ports=candidate.port_vectors()[0].tolist(),
        theta=float(candidate.THETA),
        pointer_cycle=list(owner_ring(board, 5)),
        source_angle=float(np.linalg.norm(AXIS)),
        source_sha256={str(p.relative_to(ROOT)): fingerprint(p) for p in relevant},
    )
    assert all(b in board.neighbours[a] for a, b in zip(cfg["route"], cfg["route"][1:]))
    dump(HERE / "instrument.json", instrument, write)
    material = full(instrument)
    labs = []
    for seed in (*law.SEEDS, *PRECISION):
        rng = np.random.default_rng(seed)
        precision = seed in PRECISION
        n = 2**38 if precision else law.N
        variables = (
            ("return", "erased", "uncoupled")
            if precision
            else ("local", "return", "erased", "hold", "reversed", "uncoupled")
        )
        labs.append(
            dict(
                seed=seed,
                standard=standard(rng, n),
                banks={
                    tag: {
                        arm: terminal(rng, n, arm, tag, instrument, material)
                        for arm in ("low", "high")
                    }
                    for tag in variables
                },
            )
        )
    dump(HERE / "records.json", labs, write)
    print(
        "Four original-start stations reproduced, including independent kinetic and address registers."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--write", action="store_true", help="create the published native record"
    )
    main(parser.parse_args().write)
