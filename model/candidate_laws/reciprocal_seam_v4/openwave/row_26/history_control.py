"""Same three regions at every undisturbed age. Different histories at 481."""

import json
from pathlib import Path

import numpy as np

from ... import source
from . import single_history as sh, live_prompt

OUT = Path(__file__).with_suffix(".json")
SCALE = 40_000_000
UNIT = 10**12
COEFF = (4700, -18, 576, 50, 25, 0, 125)


def hidden(layers):
    """Return 2520 times the rotation average of the binary perturbation."""
    bank = 2520 * sh.family.o.mean_plane()
    z = bank.round() + 0j
    columns = [z]
    a, b = layers
    for _ in range(3):
        z = 4 * b @ a @ z
        columns.extend((z + z.conj().T, (z - z.conj().T) / 1j))
    result = sum(c * m for c, m in zip(COEFF, columns, strict=True))
    assert np.array_equal(result, result.round()) and np.trace(result) == 0
    return result


def distributions():
    data, gates = sh.family.inputs()
    diff = hidden(gates) / (2520 * SCALE)
    r = data["reference"]
    return (r - diff, r, r + diff), gates


def read():
    states, gates = distributions()
    minus, ref, plus = states
    a, b = gates
    delta = hidden(gates)
    assert np.array_equal(16 * b @ a @ delta @ a.conj().T @ b.conj().T, 16 * delta)
    for h in (delta, 4 * a @ delta @ a.conj().T):
        for j in range(3):
            assert not np.any(sh.family.o.region(h, j, 3))
    bounds = abs(COEFF[0]) + sum(
        abs(c) * 2 * 4 ** ((j + 1) // 2) for j, c in enumerate(COEFF[1:], 1)
    )
    assert bounds == 27852 and bounds * 10**6 < 699 * SCALE
    for i, j in live_prompt.echo.PAIRS:
        first = (i - (i > j)) % 2
        inputs = states if not first else [a @ r @ a.conj().T for r in states]
        c = live_prompt.measure(inputs, i, j, first)
        assert max(c) - min(c) < 1e-13
    whole = sh.family.whole_meter(ref)
    score = np.trace((plus - minus) @ whole).real
    returns = np.array([sh.signals(r, gates) for r in states])
    return dict(
        inputs={f.name: source.digest(f) for f in [sh.OUT, live_prompt.OUT]},
        observer=481,
        unit=UNIT,
        trial_order=["minus", "reference", "plus"],
        returns=np.rint(returns * UNIT).astype(int).tolist(),
        plus_minus_whole_score=round(UNIT * score),
        central_repeat=np.rint(
            [sh.family.repeats(r, gates)[1, 0] * UNIT for r in states]
        )
        .astype(int)
        .tolist(),
        norm_ceiling=bounds,
        scale=SCALE,
        physical_gravity=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
