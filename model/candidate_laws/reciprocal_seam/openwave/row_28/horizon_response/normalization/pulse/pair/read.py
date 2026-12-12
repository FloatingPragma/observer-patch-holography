"""Two opposite colour orders sampling the same terminal field."""

from hashlib import sha256
from math import pi, sqrt, exp, cos, sin, log
from pathlib import Path
import json

import numpy as np

from .. import read as pulse
from .....record_ball.area import read as pairs
from .....record_ball.recovery.vacuum.ray.first import read as first

HERE = Path(__file__).resolve().parent
ground = first.ground
ball = pulse.ball
UNIT = ball.IDENTITY
CODE = [1, 2]
f = pulse.frequency


def prepared():
    # k,a,b,j with initial R,A,A,R. Exchange a,b after the two half exchanges.
    g = pairs.prepare(pi / 2, pi / 2, UNIT, UNIT)
    h = np.kron(np.kron(UNIT, ball.exchange(pi)), UNIT) @ g
    selected = h.reshape(4, 4)[np.ix_(CODE, CODE)]
    assert abs(np.linalg.norm(selected) ** 2 - 0.5) < 1e-14
    np.testing.assert_allclose(2 * selected, -ball.Y, atol=1e-14, rtol=0)
    return h


def gate():
    labels = ground.ref.ports()[0]
    w = ground.ref.parent.channel.phases()[5]
    u = ball.exchange(pi / 4)[1:3, 1:3]
    a, r = [u.conj().T @ np.diag([labels[k, k], w]) @ u for k in (0, 2)]
    js = ground.ref.js
    p, _ = js.turns()
    t = js.pulse(p[1], -15) * js.pulse(p[2], -15)
    for v, phase in [
        ([-js.PHI, 1, 0, 0, 0], -js.I),
        ([1, js.PHI, 0, 0, 0], 1),
        ([0, 0, 0, 0, 1], js.I),
    ]:
        col = js.matrix([[x] for x in v])
        assert t * col == col.scalarmul(phase)
    return a, r


def propagate(field, quarter, split, psi):
    """Both flags before any conditioning on the logical code."""
    delta = np.exp(-1j * np.array([(field + 2) ** 2, (field - 2) ** 2]) / 108)
    phase = [[-1j, 1j], [1, 1j]] if quarter else [[1, 1], [1, 1]]
    ops = np.stack(
        [
            (u.conj().T @ np.diag(delta * q) @ u)[:, 0]
            for q, u in zip(phase, split, strict=True)
        ],
        axis=1,
    )
    np.testing.assert_allclose(np.sum(abs(ops) ** 2, axis=0), 1, atol=1e-14, rtol=0)
    assert abs(ops[1, 0]) < 1e-14
    v = psi.reshape(4, 4)
    exchange = ball.exchange(pi)
    keep = np.kron(UNIT, np.diag(ops[0]))
    one = v @ keep.T
    two = one @ exchange.T @ keep.T @ exchange.T

    def branch(x):
        return sqrt(2) * x[np.ix_(CODE, CODE)].ravel()

    np.testing.assert_allclose(
        branch(two), branch(v) * np.prod(ops[0]), atol=1e-14, rtol=0
    )
    return branch(one), branch(two), two.ravel()


def projector(v):
    return np.outer(v, v.conj())


def assay(var, mu, quarter, split, psi):
    angle = 2 * mu / 27
    unit = 1j if quarter else 1
    z = unit * exp(-2 * var / 729) * complex(cos(angle), sin(angle))
    z2 = (unit**2).real * exp(-8 * var / 729) * cos(2 * angle)
    s = (1 + z.real) / 2
    second = (3 + 4 * z.real + z2) / 8
    deficit = s - abs((1 + z) / 2) ** 2
    assert abs(deficit - (1 - abs(z) ** 2) / 4) < 1e-14 and deficit > 0
    grid, w = np.polynomial.hermite.hermgauss(22)
    values = [propagate(mu + sqrt(2 * var) * x, quarter, split, psi) for x in grid]

    def density(k):
        return sum(a * projector(v[k]) for a, v in zip(w, values, strict=True)) / sqrt(
            pi
        )

    one, two, full = [density(k) for k in range(3)]
    g = psi.reshape(4, 4)[np.ix_(CODE, CODE)] * sqrt(2)
    np.testing.assert_allclose(two, s * projector(g.ravel()), atol=2e-14, rtol=0)
    home = np.trace(one.reshape(2, 2, 2, 2), axis1=1, axis2=3)
    np.testing.assert_allclose(home, np.diag([1, s]) / 2, atol=2e-14, rtol=0)
    logical = (np.kron(ball.X, ball.X) + np.kron(ball.Y, ball.Y)) / 2
    rate = np.trace(full @ np.kron(logical, logical)).real
    assert abs(rate + s / 2) < 2e-14
    selected = sum(
        weight * np.linalg.norm(v[1]) ** 4 for weight, v in zip(w, values, strict=True)
    ) / sqrt(pi)
    assert abs(selected - second) < 2e-14 and second > s * s
    # Condition rejection on double success and one transverse partner sign.
    state = np.array([1, 1j]) / sqrt(2)
    cut = np.kron(UNIT, state.conj())
    removed = cut @ two @ cut.conj().T
    assert abs(np.linalg.det(removed)) < 1e-14
    assert abs(removed.trace() - s / 2) < 1e-14
    return dict(
        balance=f(s),
        after_one=f((1 + s) / 2),
        radial_sign=f((1 - s) / (1 + s)),
        logical_correlation_per_start=f(rate),
        first_mixed_minor=f(deficit / 4),
        independent_correlation=f(-1 + deficit / s),
        transverse_loss=f(s / 2),
        transverse_minor_fresh=f((s * s - (s - deficit) ** 2) / 16),
        twice=f(second),
        second_given_first=f(second / s),
        excess=f(second - s * s),
        first_log=f(-log(s)),
        next_log=f(-log(second / s)),
    )


def read():
    core = ground.HERE / "record.json"
    data = json.loads(core.read_bytes())
    native = ground.tr.HERE / "record.json"
    assert sha256(native.read_bytes()).hexdigest() == data["transfer"]
    trial = json.loads(native.read_bytes())
    survey = ball.path(None)
    assert survey["manifests"][data["run"]] == data["manifest"]
    assert survey["ports"] == trial["ports"]
    _, _, c = ground.setup()
    assert ground.passive(c, trial) == data["passive"]
    split = gate()
    psi = prepared()
    info = []
    for station, cal in zip(trial["stations"], data["passive"], strict=True):
        assert station["edge"] == cal["edge"]
        entry = dict(
            edge=cal["edge"],
            count=station["count"],
            receiver=station["clock"]["owner"],
            spectator=station["route"]["spectator"],
            variance=cal["variance"],
        )
        for q, name in enumerate(["plain", "quarter"]):
            bank = {}
            for arm in ("live", "blank"):
                bank[arm] = a = assay(
                    cal["variance"],
                    cal["inferred"] if arm == "live" else 0,
                    q,
                    split,
                    psi,
                )
                assert abs(1 - a["balance"] - 3 * cal[arm][q]) < 2e-12
            bank["change"] = f(-3 * (cal["live"][q] - cal["blank"][q]))
            entry[name] = bank
        info.append(entry)
    return dict(
        release=survey["release"],
        manifests=survey["manifests"],
        sites=survey["sites"],
        receipt_sha256=sha256(core.read_bytes()).hexdigest(),
        transfer_sha256=data["transfer"],
        receivers=info,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
