"""A mixed stationary phase on two separated circulation probes."""

from hashlib import sha256
from itertools import combinations
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...research.free_records.box import cli
from ..probe_scale import response
from . import threshold

INPUTS = {
    "outer": (1, 0, 1),
    "middle": (1, 0, -1),
    "broad": (1, 1, 1),
    "fine": (1, -1, 1),
}
LOW = np.array([0, 3, 5])
OMIT = [0, 2, 3]


def calibration():
    raw = Path(__file__).with_name("origin.json").read_bytes()
    p = json.loads(raw)["panels"]
    g = p["panel_01"]["exchange"]
    chi = (p["panel_00"]["prices"][1] - p["panel_01"]["prices"][1]) / 6
    return g, chi, sha256(raw).hexdigest()


def predict(u, g, chi):
    """In the four location basis, omit every scalar electric term."""
    cuts = np.arange(4)[:, None] < np.arange(1, 4)
    d = np.diag(4 * chi * ((1 - 2 * cuts) @ u))
    dif = np.diff(np.eye(4), axis=0)
    mid = g * np.outer(dif[1], dif[1])
    outer = g * dif[::2].T @ dif[::2]
    f = expm(-1j * (outer + d)) @ expm(-1j * (mid + d))
    a, w = np.linalg.eig(f)
    p = -np.angle(a)
    ix = np.argsort(p)
    p, w = p[ix], w[:, ix]
    assert p[-1] - p[0] < pi
    return p, w


def charge_reader(ret):
    gaps, cond = threshold.recover_sharp(ret)
    # Ordered bands follow from the uniform perturbation bound, see induced.md.
    assert gaps[0] < pi / 3 - 4 / 9
    assert gaps[2] < pi / 2 - 4 / 9
    assert gaps[3] < 2 * pi / 3 - 4 / 9
    c = float(gaps[LOW].sum() / 4)
    # Recover the weights with no further readings. Test outside the window.
    freq = np.r_[0.0, gaps]
    weights = np.linalg.lstsq(np.cos(np.outer(np.arange(13), freq)), ret, rcond=None)[0]
    assert weights.min() > 0.01
    return c, float(np.cos(24 * freq) @ weights), gaps, cond


def visit(u, g, chi, zero, basis):
    th, r = predict(u, g, chi)
    # Relative sweep action on the launch boundary, expressed in zero-input modes.
    v = basis.conj().T @ r
    h = (v * (th - th.mean())) @ v.conj().T
    excised = np.linalg.eigvalsh(h[np.ix_(OMIT, OMIT)])[0]
    s, _, at = threshold.setup(threshold.BALANCE + u)
    assert at[0] == 0
    ret = [float(abs(s.evolve(2 * n)[0]) ** 2) for n in range(13)]
    held = float(abs(s.evolve(48)[0]) ** 2)
    c, forecast, gaps, cond = charge_reader(ret)
    pred = sorted(b - a for a, b in combinations(th, 2))
    np.testing.assert_allclose(gaps, pred, rtol=0, atol=1e-7)
    assert abs(c - th.mean() + th[0]) < 1e-10
    assert abs(held - forecast) < 1e-7
    assert abs(held - abs(np.exp(-24j * th) @ abs(r[0]) ** 2) ** 2) < 1e-12
    return dict(
        returns=ret,
        gaps=gaps.round(7).tolist(),
        centered_shift=c - zero,
        without_first=float(-excised - zero),
        prediction24=round(forecast, 7),
        return24=held,
        log10_condition=round(float(np.log10(cond)), 2),
    )


def read(mounted=False):
    chart = response.wiring(mounted)

    def edges(p):
        return {frozenset(e) for e in zip(p, p[1:])}

    a, _, b = chart["loops"]
    assert not edges(a).intersection(edges(b))
    g, chi, digest = calibration()
    neutral, q = response.ruler()
    p, v = predict(np.zeros(3), g, chi)
    zero = float(p.mean() - p[0])
    np.testing.assert_allclose(p, pi * np.array([0, 1, 3, 5]) / 6, rtol=0, atol=1e-13)
    cases = {}
    for name, x in INPUTS.items():
        u = np.array(x)
        power = (q.T @ u) ** 2 / (u @ u)
        trials = [visit(sign * u, g, chi, zero, v) for sign in (1, -1)]
        shift = sum(t["centered_shift"] for t in trials) / 2
        compressed = sum(t["without_first"] for t in trials) / 2
        cases[name] = dict(
            profile=list(x),
            power=power.tolist(),
            positive=trials[0],
            negative=trials[1],
            mean_shift=shift,
            relative_price=float(1 - shift / (2 * chi * (u @ u))),
            mean_without_first=compressed,
        )
    a, b = cases["outer"], cases["middle"]
    mixed = 2 * (b["mean_shift"] - a["mean_shift"])
    assert -0.02821 < mixed < -0.02820
    assert abs(b["mean_without_first"] - b["mean_shift"]) < 1e-11
    return dict(
        chart=chart,
        origin_sha256=digest,
        exchange=g,
        electric=chi,
        neutral=neutral,
        zero_spread=zero,
        cases=cases,
        outer_mixed=mixed,
        outer_mixed_without_first=2
        * (b["mean_without_first"] - a["mean_without_first"]),
    )


if __name__ == "__main__":
    cli(read, __file__)
