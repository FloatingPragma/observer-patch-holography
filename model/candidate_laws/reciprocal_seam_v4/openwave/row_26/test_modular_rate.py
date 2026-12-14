import json

import numpy as np

from . import boundary_signals as bs
from . import modular_rate as m


def test_observed_sign_product_and_weight_precision():
    data = m.read()
    assert data == json.loads(m.OUT.read_bytes())
    raw = json.loads(bs.OUT.read_bytes())
    ref = raw["readings"]["reference"]
    signed = np.array(ref["signed_even"]) / bs.SCALE
    inv = np.linalg.inv(bs.matrix(True, bs.STOPS))
    norm = abs(inv[1:]).sum(0).max()
    assert norm < 50
    p = np.r_[1, signed[np.array(bs.STOPS) // 2 - 1]] @ inv
    assert np.max(abs(p - np.array(ref["weights"]) / bs.SCALE)) + 2e-7 * norm < float(
        m.ERR
    )

    # Full three-colour release, both projections and both mismatches included.
    states, (a, b) = bs.sr.inputs()
    rho = states["reference"]
    swap = bs.sr.o.swaps(3)(2, 3)
    proj = [(np.eye(243) + s * swap) / 2 for s in (-1, 1)]
    f = b @ a
    rates = np.array(
        [[np.trace(y @ f @ x @ rho @ x @ f.conj().T).real for y in proj] for x in proj]
    )
    assert abs(rates.sum() - 1) < 1e-11
    assert abs(2 * rates.trace() - 1 - data["measured"] / m.UNIT) < 1e-9


def test_clock_control():
    bank, d = bs.lines()
    p = bs.weights(bs.sr.inputs()[0]["reference"])
    prices = -np.log(p / d)
    swap = bs.sr.o.swaps(3)(2, 3)
    blocks = bank * d[:, None, None] @ swap
    sq = np.einsum("ijk,lkj->il", blocks, blocks).real / d[:, None]
    assert np.max(abs(sq.sum(1) - 1)) < 1e-12
    upper = np.asarray(m.swaps(m.b.read()), dtype=float)
    assert np.max(sq - upper) < 1e-12

    def corr(phase):
        return np.sum(p[:, None] * sq * np.cos(phase[:, None] - phase))

    out = m.read()
    for t, low in out["lower_at_most_rate"].items():
        assert corr(float(t) * prices) > low / m.UNIT
    # Replacing the proposed generator by the actual sweep restores the reading.
    _, (a, b) = bs.sr.inputs()
    angles = np.angle(np.einsum("ijk,kj->i", bank, b @ a))
    assert abs(corr(angles) - out["measured"] / m.UNIT) < 1e-9
    # Large windings defeat an unrestricted extrapolation of the lower bound.
    assert corr(11.867 * prices) < corr(angles) < corr(11.869 * prices)
    assert corr(2 * angles) > 0.384
    assert corr(2 * 11.868 * prices) < 0.23
    assert (
        np.ptp(prices) < 4
    )  # Second-sweep change is below .008 across this half-width.
