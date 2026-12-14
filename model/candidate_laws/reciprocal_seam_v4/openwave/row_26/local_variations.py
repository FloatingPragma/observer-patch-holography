"""Two successive nonselective parity tests confined to the middle triple."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import branch_bounds, history_entropy as h

src = h.h.family
OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
BLOCKS = 16
WIDTH = 32


def mix(rho, f):
    """Average over BLOCKS independent waits uniform on 0,...,31 sweeps."""
    # Common rotations give zero coherences between colour populations.
    words = np.indices((3,) * 5).reshape(5, -1)
    index = (words == 1).sum(axis=0) + 6 * (words == 2).sum(axis=0)
    assert np.max(abs(rho[index[:, None] != index[None, :]])) < 1e-13
    out = np.zeros_like(rho)
    for value in np.unique(index):
        ids = np.flatnonzero(index == value)
        ix = np.ix_(ids, ids)
        power = f[ix]
        state = rho[ix]
        for k in range(5):
            for _ in range(BLOCKS):
                state = (state + power @ state @ power.conj().T) / 2
            power = power @ power
        out[ix] = state
    return out


def prepare(ref, a, b, count):
    """Keep the two eigenspaces coherent internally and retain both results."""
    rho = ref
    record = []
    for n, gate in enumerate((a, b)):
        if n < count:
            swap = src.o.swaps(3)(2 - n, 3 - n)
            record.append((1 - np.trace(rho @ swap).real) / 2)
            rho = (rho + swap @ rho @ swap) / 2
        rho = gate @ rho @ gate.conj().T
    return rho, record


def measure(rho, gates):
    repeats = src.repeats(rho, gates)[[0, 2], 0]
    returns = h.h.signals(rho, gates)
    return np.r_[repeats, returns[h.STOPS]]


def decode(delta):
    s = src.o.patch.prepare()[0]
    x, y = -4 * delta[:2]
    return np.array(
        [np.pi * (x + y) / 2, 2 * s * (x + 6 * y) / 7, delta[2:] @ h.coefficients()]
    )


def bound():
    data = branch_bounds.read()
    # Separate the witness centres by .201, including the residual disks.
    for i, row in enumerate(data["witness"]):
        for other in data["witness"][:i]:
            square = sum(
                (a - b) ** 2 for a, b in zip(row["z"], other["z"], strict=True)
            )
            assert square > F(".201") ** 2 * data["witness_unit"] ** 2
    loss = F(9, 2) * F(10, WIDTH) ** BLOCKS
    assert loss < F(".00000004")
    return str(loss)


def encode(x):
    return np.rint(np.asarray(x) * UNIT).astype(int).tolist()


def read():
    chart = json.loads(h.OUT.read_bytes())["chart"]
    assert chart["level"] == 4 and chart["holders"] == [291, 290, 481, 483, 480]
    states, gates = src.inputs()
    ref = states["reference"]
    a, b = gates
    base = measure(ref, gates)
    trials = []
    for count in [1, 2]:
        post, signs = prepare(ref, a, b, count)
        raw = measure(post, gates)
        delayed = measure(mix(post, b @ a), gates)
        trials.append(
            dict(
                measured_links=[3, 2][:count],
                odd=encode(signs),
                immediately=encode(raw),
                after_wait=encode(delayed),
                immediate_decoder_control=encode(decode(raw - base)),
                calibrated=encode(decode(delayed - base)),
            )
        )
    return dict(
        inputs={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in [h.OUT, src.OUT, branch_bounds.OUT]
        },
        manifest_sha256=chart["manifest_sha256"],
        holders=chart["holders"],
        unit=UNIT,
        independent_waits=BLOCKS,
        uniform_sweeps=[0, WIDTH - 1],
        probability_error_bound=bound(),
        columns=["repeat_290", "repeat_483"] + [f"R{n}" for n in h.STOPS],
        derived=["active_shift", "middle_modular", "whole_modular"],
        reference=encode(base),
        trials=trials,
        measured_stress=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
