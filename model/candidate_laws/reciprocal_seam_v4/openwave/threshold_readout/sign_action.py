"""A direct sweep action using charge layouts and three exchange signs."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import inv
from scipy.sparse import csr_matrix, eye, kron

from . import hidden_cut as h

UNIT = 10**12
SEND = 4
RECEIVE = 6


def signs(g):
    """Resolve the five rays on positive ranks 12,34,56."""
    a, b, c = g.signs[::2]
    code, v = np.linalg.eigh(a + 2 * b + 4 * c)
    assert np.max(abs(code - [-7, -5, -3, 1, 7])) < 1e-12
    for op in (a, b, c):
        assert np.max(abs(abs((v.T @ op @ v).diagonal()) - 1)) < 1e-12
    return kron(eye(252), v, format="csr")


def frames(g, name, companion, angle):
    """Synchronize to just before A. Rotate each ray to positive launch amplitude."""
    x, v, gates, _, _, _, _ = h.chart(companion, angle, 3)
    keep = g.data[0][:, 9] == companion
    lower = g.data[0][keep] == 5
    assert lower.shape == (252, 10) and name == ("N" if companion == 4 else "P")
    u = signs(g)
    alternate = kron(eye(252), g.signs[1], format="csr") @ u
    return [aligned(x, v, gates, lower, basis) for basis in (u, alternate)]


def aligned(x, v, gates, lower, u):
    y = u.T @ x
    r = abs(y)
    assert min(r) > 0.000039
    z = y / r
    w = z.conj()[:, None] * (u.T @ v @ u).toarray() * z
    assert np.linalg.norm(w @ r - r) < 1e-11
    assert np.linalg.norm(w.conj().T @ w - np.eye(len(w))) < 1e-10
    return x, gates, lower, u, r, w


def impulse(data):
    """Derive the one- and two-sweep slopes in square-root probability units."""
    _, _, _, _, r, w = data
    size = len(r) // 5
    p = np.linalg.norm(r.reshape(-1, 5), axis=1)
    i = np.arange(len(r))
    lift = csr_matrix((r / p[i // 5], (i, i // 5)), shape=(len(r), size))
    first = -w.imag
    second = -(w.real @ w.imag + w.imag @ w.real)
    return (r, first, second), (p, lift.T @ first @ lift, lift.T @ second @ lift)


def meter(r, k, t, target):
    """Two terminal scores, independent of the choice of source pulse."""
    one = np.outer(r, r)
    j = inv(k + one)
    assert np.linalg.norm((k + one) @ j - np.eye(len(k))) < 1e-8
    assert np.linalg.norm(j) < 23000
    j -= one
    c = target * r
    # y_3 = T K^-1 y_2 - K K^-T y_1 on a direct action.
    scores = np.array([-c @ k @ j.T, c @ t @ j]) / r
    scale = np.ceil(np.max(abs(scores), axis=1)).astype(int)
    return (1 + scores / scale[:, None]) / 2, scale


def trials(data):
    """One finite phase on the middle lower. No record until the chosen stop."""
    x, gates, lower, u, _, _ = data
    sender = np.repeat(lower[:, SEND], 5)
    y = x[:, None] * np.where(sender[:, None], np.array([1j, -1j]), 1)
    results = []
    for _ in range(3):
        for gate in gates:
            y = gate @ y
        results.append(abs(u.T @ y) ** 2)
    return np.array(results)


def reports(port, frequencies):
    """Keep the two raw scores on each sign. Recover slope from their differences."""
    scores, scale = port
    readings = np.einsum("ij,ijk->ik", scores, frequencies)
    assert readings.min() >= 0 and readings.max() <= 1
    return dict(scales=scale.tolist(), scores=record(readings))


def record(values):
    return np.rint(np.asarray(values) * UNIT).astype(np.int64).tolist()


def panel(data, alt):
    _, _, lower, _, _, _ = data
    full, coarse = impulse(data)
    rec = lower[:, RECEIVE]
    joint = meter(*full, np.repeat(rec, 5))
    charge = meter(*coarse, rec)
    raw = trials(data)
    summed = raw.reshape(3, 252, 5, 2).sum(axis=2)
    other, compressed = impulse(alt)
    for a, b in zip(coarse, compressed, strict=True):
        assert np.linalg.norm(a - b) < 1e-10
    crossed = meter(*other, np.repeat(rec, 5))
    extra = trials(alt)
    assert np.linalg.norm(summed - extra.reshape(3, 252, 5, 2).sum(axis=2)) < 1e-11
    return dict(
        joint=reports(joint, raw[:2]),
        crossed=reports(crossed, extra[:2]),
        charge=reports(charge, summed[:2]),
        held=record(rec @ summed[2]),
    )


def read(mounted=False):
    chart = h.s.wiring(mounted)
    launch = Path(h.m.__file__).with_suffix(".json").read_bytes()
    prior = Path(h.clock.__file__).with_suffix(".json").read_bytes()
    source = json.loads(prior)
    assert all(source[k] == v for k, v in chart.items())
    assert sha256(launch).hexdigest() == source["sources"]["nine_meter.json"]
    g = h.s.Guide()
    doc = dict(
        **chart,
        held_layers=list(map(list, h.m.LAYERS)),
        sector_clock_sha256=sha256(prior).hexdigest(),
        unit=UNIT,
        send=SEND,
        receive=RECEIVE,
        counts=[4, 8, 12],
        phase_signs=[1, -1],
    )
    for name, companion in (("N", 4), ("P", 5)):
        q = json.loads(launch)[name]["phase"] / h.s.UNIT
        doc[name] = panel(*frames(g, name, companion, q))
    return doc


verify = h.s.replay("N", "P")
if __name__ == "__main__":
    h.s.p.e.cli(read, __file__, verify=verify)
