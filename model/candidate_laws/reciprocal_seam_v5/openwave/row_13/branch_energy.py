"""Transfer a dimensionless signed price to the two-order end of the World ten."""

import json
from pathlib import Path

import numpy as np

from ..action import polarization
from ..row_14 import uniform as u

OUT = Path(__file__).with_suffix(".json")
UNIT = u.profile.UNIT


def residual(data, calibration, eps):
    """Recover the Hermitian change of K and a worst-case operator error."""
    p, strict = np.array(calibration) / UNIT
    assert p > eps
    r = (strict - 0.5) / p
    dr = (1 + abs(r)) * eps / (p - eps)
    (a, b), *rows = data
    a, b = np.array([a, b]) / UNIT
    odd, high, end_odd, end_high = np.array(rows) / UNIT
    c = odd[3] - odd[2] + 1j * (odd[4] - odd[5])
    dc = 2 * np.sqrt(2) * eps
    assert min(a, b) > eps and abs(c) > dc
    change = end_odd - odd + r * (end_high - high)
    x, y = change[:2] / [a, b]
    off = (change[2] - change[3] + 1j * (change[5] - change[4])) / (2 * c)
    err = 2 * eps * (1 + abs(r) + dr) + dr * max(abs(end_high - high))
    bound = (err + eps * max(abs(x), abs(y))) / (min(a, b) - eps)
    bound += (np.sqrt(2) * err + dc * abs(off)) / (abs(c) - dc)
    return np.array([[x, off], [off.conjugate(), y]]), abs(c), bound


def report():
    reg = u.chart()
    u.profile.register(dict(reg, active=list(map(list, u.split_cost.LAYERS))))
    guide = u.profile.source.guide(False)
    u.embedding(guide)
    ref = json.loads((u.profile.HERE / "profile.json").read_bytes())
    source = json.loads(polarization.FILE.read_bytes())
    assert source["manifest"] == ref["manifest"] == reg["manifest"]
    rates = polarization.read(1)
    np.testing.assert_allclose(rates, source["blocks"][0]["first"], atol=1e-12, rtol=0)
    inputs = []
    for arm, companion in (("N", 4), ("P", 5)):
        phase = ref[arm]["duration_and_phase"][1]
        v, _ = u.profile.line(
            guide, {"unit": ref["unit"], arm: {"phase": phase}}, arm, companion
        )
        # Fix a reproducible reference for preparing the four quadratures.
        entry = v[np.flatnonzero(abs(v) > 0.02)[0]]
        inputs.append(v * (entry.conjugate() / abs(entry)))
    first = np.column_stack(inputs)
    for layer in reg["layers"][:2]:
        first = guide.layer(layer) @ first
    e7, e8 = np.repeat(guide.data[3][:, 7:9], 5, axis=0).T
    pair, high = e7 == 3, e8 == 3
    assert np.all(first[e8 != 0, 0] == 0) and np.all(first[~high, 1] == 0)
    a, b = first.T
    start = np.column_stack(
        [a, b] + [(a + z * b) / np.sqrt(2) for z in (1, -1, 1j, -1j)]
    )
    swap = guide.gates[8][0]
    turn = guide.layer(reg["layers"][2])

    def counts(x):
        return u.profile.record((abs(x) ** 2).sum(0))

    def read(x):
        return [counts(((x - swap @ x) / 2)[pair]), counts(x[pair & high])]

    raw = [counts(first[pair]), *read(start)]
    return {
        "manifest": reg["manifest"],
        "homes": reg["holders"],
        "source": source["homes"],
        "unit": UNIT,
        "sharp_strict": u.profile.record(np.array(rates)),
        "launch": ["N", "P", "1", "-1", "i", "-i"],
        "rows": ["pair_N_P", "odd_B", "high_B", "odd_C", "high_C"],
        "free": raw + read(turn @ start),
        "flip": raw + read(turn @ (start * np.where(high, -1, 1)[:, None])),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
