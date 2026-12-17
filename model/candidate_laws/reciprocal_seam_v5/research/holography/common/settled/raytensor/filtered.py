"""Positive two-copy relay at the aperture of a calibrated v5 filter."""

import argparse
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from ..scatter import path
from ..sky import sky
from ..skyboost import compare
from ..skywalk import gain
from . import experiment, pairs, panel

HERE = Path(__file__).parent
SEED = 202612171433
N = 1 << 33
K = pi / 4
RHO = float(panel.RHO)


def contacts(f):
    # Check the filter and the terminal signs on the physical 8-site tree.
    transfer = np.eye(8, dtype=complex)[:, 2:4]
    for op in f.code:
        if op in "hj":
            transfer[4 + int(op == "j")] = 0
        else:
            transfer = path.hardware()[0][2 + int(op)] @ transfer
    gate, _ = compare.native(f.code, 2)
    # The eight-site sector strips the common electric phase. The
    # six-site reference includes it. Compare the maps up to this phase.
    gain.eq(transfer[2:4], f.target)
    phase = gate[0, 0] / f.target[0, 0]
    gain.eq(abs(phase), 1)
    gain.eq(phase * transfer[2:4], gate)
    gain.eq(transfer[[0, 1, 4, 5, 6, 7]], 0)
    obs = []
    for axis in "XYZ":
        word, yes, no = sky.analysis(2, axis)
        q = path.walk(word) @ transfer
        for accepted in [yes, no]:
            e = q[accepted].conj().T @ q[accepted]
            # Uniform choice, sharp vacancy at all other sites before filtering.
            full = (
                sum(path.extract(j).conj().T @ e @ path.extract(j) for j in range(2))
                / 2
            )
            gain.eq(full, np.kron(e, np.eye(2)) / 4)
            obs.append(e / 4)
    return np.array(obs)


def tickets(f, v):
    op = contacts(f)
    rho = (sky.EYE + np.einsum("ki,ijl->kjl", v, sky.PAULI)) / 2
    rates = np.einsum("ijk,nkj->ni", op, rho).real.reshape(len(v), 3, 2)
    assert np.min(rates) > -1e-13
    success = rates[:, 0].sum(axis=1)
    gain.eq(rates.sum(axis=2), np.repeat(success[:, None], 3, axis=1))
    # One unconditional ticket and two per axis for disagreement.
    return (success**2 + 4 * rates.prod(axis=2).sum(axis=1)) / 7


def receive(rng, prob, activation):
    rows = []
    for sign in [1, -1]:
        misses = int(rng.negative_binomial(N, prob))
        active = 0.5 + sign * activation / 4
        outcomes = rng.multinomial(N, [active / 2, (1 - active) / 2, 0.5])
        rows.append([misses, *outcomes.tolist()])
    price = 2 * K * 18 * (rows[0][1] - rows[1][1]) / N
    return {"miss_odd_even_absent": rows, "action": price}


def run():
    data = sky.registration()
    gain.check_codes()
    v, w, _ = panel.design()
    frames = panel.settings()
    source, control = [pairs.latent(frames[0], m)[1] for m in (False, True)]

    def active(tab):
        return np.array(2 * (tab[:, 0] - tab[:, 1]), float) / w

    drive = active(source)
    gain.eq(active(control), 0)
    rng = np.random.default_rng(SEED)
    records = []
    for f in frames:
        x = np.array(f.normal[1:], float) / float(f.normal[0])
        acceptance = tickets(f, v)
        mean = float(f.gain * f.normal[0]) ** 2 / 32
        gain.eq(w @ acceptance, mean)
        q = w * acceptance / mean
        gain.eq(q, panel.transition(x[None], v, w)[0])
        delta = round(float(q @ drive), 14)
        predicted = RHO * (1 / 6 - (x @ np.array([0.6, 0.8, 0])) ** 2)
        gain.eq(delta * 9, predicted)
        records.append(
            {
                "receiver": list(map(str, f.normal)),
                "probability": mean,
                "full": receive(rng, mean, delta),
                "mixed": receive(rng, mean, 0.0),
                "sharp_position": receive(rng, mean, 0.0),
                "shuffled": receive(rng, mean, 0.0),
                "single_bank": K * predicted,
                "required_raw": predicted / (3 * (1 - RHO)),
                "required_corrected": predicted / (12 * RHO),
            }
        )
    return experiment.rounded(
        {
            "manifest": data["manifest"],
            "extract": data["extract"],
            "pilots": panel.native(),
            "seed": SEED,
            "accepted": N,
            "width": 2 * K * 18 * sqrt(26 / N),
            "receipt": records,
        }
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run()
    out = HERE / "filtered.json"
    if args.write:
        out.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        experiment.replay(data, json.loads(out.read_text()))
    print("width", data["width"])
    for i in (0, 7, 10):
        row = data["receipt"][i]
        print(
            i,
            row["probability"],
            row["full"]["action"],
            row["single_bank"],
            row["required_raw"],
            row["required_corrected"],
        )


if __name__ == "__main__":
    main()
