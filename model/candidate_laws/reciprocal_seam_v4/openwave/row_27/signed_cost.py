"""Native colour port, active visit repeats and the withheld count 18."""

import json
from pathlib import Path

import numpy as np

from . import port_pulse as port
from ..row_26 import boundary_signals as b

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
SIGNS = (1, -1, 0)
HOLD = 18


def pack(x):
    return np.rint(np.asarray(x) * UNIT).astype(int).tolist()


def repeat_effect():
    """First holder repeats its colour across one visit in a random common basis."""
    i, j = np.indices((3, 3))
    bases = [np.eye(3)] + [
        np.exp(2j * np.pi * (a * i * i + i * j) / 3) / np.sqrt(3) for a in range(3)
    ]
    pairs = np.stack([np.kron(v, v) for B in bases for v in B.T])
    return np.eye(9) / 2 + pairs.T @ pairs.conj() / 8


def local(rho, i, d):
    a = 3**i
    c = 243 // (a * d)
    return np.einsum("ijkilk->jl", rho.reshape(a, d, c, a, d, c))


def trial(y, gates, repeat):
    detectors = np.stack(port.rays())
    hits, rates = [], []
    for n in range(24):
        rates.append(
            [np.trace(repeat @ local(y, j, 9)).real for j in (n % 2, n % 2 + 2)]
        )
        g = gates[n % 2]
        y = g @ y @ g.conj().T
        hits.append(np.diag(detectors.conj() @ local(y, 4, 3) @ detectors.T).real)
    return np.asarray(hits), np.asarray(rates)


def read():
    inputs, gates = b.sr.inputs()
    prior = json.loads(b.OUT.read_bytes())
    assert prior["chart"]["holders"] == list(port.PATH)
    assert prior["chart"]["field"] == [2, 3, 4, -1]
    assert list(b.STOPS) == prior["pulse_stops"] and HOLD not in b.STOPS
    coeff = np.asarray(prior["at_eighteen"]) / prior["scale"]
    repeat = repeat_effect()
    lam = (1 + np.cos(port.ANG)) / 2
    out = {}
    for name, rho in [("reference", inputs["reference"]), ("max_hidden", b.fit()[0])]:
        arms = []
        for sign in SIGNS:
            op = np.kron(port.exposure(sign * port.ANG), np.eye(81))
            arms.append(trial(op @ rho @ op.conj().T, gates, repeat))
        hits, rates = map(np.asarray, zip(*arms, strict=True))
        blank = np.kron(np.eye(3) / 3, local(rho, 1, 81))
        _, reset = trial(blank, gates, repeat)
        target = lam * rates[2] + (1 - lam) * reset
        assert np.max(abs(rates[:2] - target)) < 1e-11
        signed = hits[0, :, 0] - hits[1, :, 0]
        pred = coeff @ np.r_[1, signed[np.array(b.STOPS) - 1]]
        assert abs(pred - signed[HOLD - 1]) < 1e-9
        assert (
            np.max(
                abs(
                    signed[1::2]
                    - np.array(prior["readings"][name]["signed_even"]) / prior["scale"]
                )
            )
            < 1e-10
        )
        price = 5 / 18 + np.pi / 2 * (3 - 4 * rates).sum(axis=2)
        out[name] = dict(
            aligned=pack(hits[:, :, 0]),
            held_analysers=pack(hits[:, HOLD - 1, :]),
            repeats=pack(rates),
            reset_repeats=pack(reset),
            internal_price=pack(price),
            predicted_18=pack(pred),
            observed_18=pack(signed[HOLD - 1]),
        )
    return dict(
        chart=prior["chart"],
        scale=UNIT,
        signs=list(SIGNS),
        pre_visit_edges_zero_based=[[0, 2], [1, 3]],
        counts=list(range(1, 25)),
        calibration=list(b.STOPS),
        held=HOLD,
        predictor=prior["at_eighteen"],
        analysers=["aligned", "orthogonal", "unbiased"],
        results=out,
        proper_delay=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
