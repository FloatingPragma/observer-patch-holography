"""Test whether a proposed sector-energy offset can be read from native booked clocks."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[6]))
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402

ANGLES = (0.0, math.pi / 5, math.pi, math.sqrt(2))
TRIALS = 2**16
SEED = 26112926052


def stocks():
    basis = np.eye(12).reshape(12, 12)

    def pure(v):
        v = v / np.linalg.norm(v)
        return np.outer(v, v.conj())

    # Register on the left, two-level retained reference on the right.
    return {
        "sectors_same_reference": pure(basis[0] + basis[6]),
        "sectors_entangled": pure(basis[0] + basis[7]),
        "within_triplet": pure(basis[0] + basis[2]),
        "complex_superposition": pure(
            basis[1] + 1j * basis[3] + basis[6] - 1j * basis[11]
        ),
    }


def effects():
    basis = np.eye(12)

    def projector(v):
        return np.outer(v, v.conj()) / np.vdot(v, v)

    return {
        "sector_0": np.kron(law.FIRST_SECTOR, np.eye(2)),
        "across_plus": projector(basis[0] + basis[6]),
        "across_i": projector(basis[0] + 1j * basis[6]),
        "bell": projector(basis[0] + basis[7]),
        "intra_minus": projector(basis[0] - basis[2]),
        "reference_one": np.kron(np.eye(6), np.diag([0, 1])),
    }


def accepted_effect(rho, obs):
    return float(np.trace(rho @ obs).real)


def transform(rho, k):
    return k @ rho @ k.conj().T


def native_table(rho, angle, obs):
    words = [((), rho)]
    # The service chosen at the second and third bookings depends on the
    # locally recorded sector branch. Use unnormalized subprobabilities.
    for j in range(3):
        following = []
        for word, held in words:
            edges = ((0, 1), (0, 7), (0, 5))
            e = edges[(j + (word[-1] if word else 0)) % 3]
            setting = math.sqrt(2) if not word or word[-1] == 0 else 0.0
            for sector, k in enumerate(law.seam_kraus(e, setting)):
                altered = k * np.exp(1j * angle * (1 - sector))
                outcome = transform(held, np.kron(altered, np.eye(2)))
                following.append((word + (sector,), outcome))
        words = following
    table = []
    for _, held in words:
        mass = float(np.trace(held).real)
        table.extend(
            [(p, mass - p) for m in obs.values() for p in [accepted_effect(held, m)]]
        )
    return np.array(table).reshape(8, len(obs), 2)


def run():
    commitment = json.loads((HERE / "clock-protocol.json").read_bytes())
    assert (
        hashlib.sha256((HERE / "CLOCK_DESIGN.md").read_bytes()).hexdigest()
        == commitment["design_sha256"]
    )
    rng = np.random.default_rng(SEED)
    bank = stocks()
    obs = effects()
    words = {}
    for name, rho in bank.items():
        base = native_table(rho, 0, obs)
        records = []
        for phase in ANGLES:
            new = native_table(rho, phase, obs)
            delta = float(np.max(np.abs(new - base)))
            sums = new.sum(axis=(0, 2))
            np.testing.assert_allclose(sums, 1.0, rtol=0, atol=2e-14)
            assert delta < 2e-14
            rows = []
            for j in range(len(obs)):
                q = new[:, j, :].ravel().clip(0, 1)
                q /= q.sum()
                raw = rng.choice(16, size=TRIALS, p=q)
                rows.append(np.bincount(raw, minlength=16).tolist())
            records.append(
                dict(angle=phase, maximum_prob_difference=delta, counts=rows)
            )
        words[name] = records
    # Same interferometer and source, supplied coherent bypass vs booked
    # service. A sector phase across an actual native booking is invisible.
    psi = bank["sectors_same_reference"]
    meter = obs["across_plus"]
    controls = {}
    for name, source, detector, diagonal in (
        ("coherent_bypass", psi, meter, [1, 1, 1, -1, -1, -1]),
        (
            "intra_triplet_booked",
            bank["within_triplet"],
            obs["intra_minus"],
            [1, -1, 1, 1, 1, 1],
        ),
    ):
        if name == "intra_triplet_booked":
            native = sum(
                transform(source, np.kron(k, np.eye(2)))
                for k in law.seam_kraus((0, 1), 0.0)
            )
        else:
            native = source
        un = np.kron(np.diag(diagonal), np.eye(2))
        probs = np.array(
            [
                accepted_effect(native, detector),
                accepted_effect(transform(native, un), detector),
            ]
        ).clip(0, 1)
        assert abs(probs[0] - probs[1]) > 1 - 1e-13
        counts = [int((rng.random(TRIALS) < p).sum()) for p in probs]
        controls[name] = dict(
            probabilities=probs.tolist(), counts=counts, per_arm=TRIALS
        )
    return dict(
        seed=SEED,
        trials=TRIALS,
        registered_design=commitment["design_sha256"],
        instruments=list(obs),
        histories=words,
        controls=controls,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    result = run()
    text = json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    path = HERE / "clock-offset.json"
    if cli.parse_args().write:
        path.write_text(text)
    else:
        assert json.loads(path.read_bytes()) == json.loads(text)
    print(
        "Native sector-offset instruments coincide on all adaptive histories and entangled controls."
    )
