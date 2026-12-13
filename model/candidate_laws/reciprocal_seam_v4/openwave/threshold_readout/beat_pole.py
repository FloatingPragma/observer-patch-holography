"""Compare two separately measured beat angles to the inverse eight-cut action."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from . import cut_action as action, inverse_field as field
from ..row_15 import nine_internal as beat

m = action.m
s = m.s
RADIUS = 0.00023
UNIT = 10**6


def chart(companion, first, angle, site):
    guide = s.Guide()
    keep = np.repeat(guide.data[0][:, 9] == companion, 5)
    f = np.repeat(guide.data[-1][:, :8], 5, axis=0)[keep]
    gates = [guide.layer(row)[keep][:, keep] for row in m.LAYERS]
    u = gates[3] @ gates[2] @ gates[1] @ gates[0]
    a = (0.5 + 0.151j) * u
    _, v = eigh((a + a.conj().T).toarray(), driver="evd")
    end = u @ v
    z = np.einsum("ij,ij->j", v.conj(), end)
    z /= abs(z)
    assert np.linalg.norm(end - v * z, axis=0).max() < 1e-7
    (ref,) = np.flatnonzero(abs(z - np.exp(-1j * first)) < 1e-8)
    lam = z / z[ref]
    (at,) = np.flatnonzero(abs(lam - np.exp(-1j * angle)) < RADIUS)

    # Fix the same sign origin as the positive question at holder 5.
    positive = np.repeat(guide.data[0][:, 5] == 1, 5)[keep]
    k = np.vdot(v[positive, ref], v[positive, at])
    pair = v[:, [ref, at]] * [1, k.conjugate() / abs(k)]
    ports = np.vstack((np.ones(4), beat.PHASES)) / np.sqrt(2)
    launch = abs(pair @ ports) ** 2
    price = np.zeros(2)
    for layer, gate in zip(m.LAYERS, gates, strict=True):
        h = guide.generator(layer)[keep][:, keep]
        price += np.sum((pair.conj() * (h @ pair)).real, axis=0)
        pair = gate @ pair

    # Compute all output columns at their specific appointments. In the same
    # calculation propagate a separate four-preparation comparison.
    clocks = action.starts(range(8))
    rows = np.empty((8, len(z)), complex)
    probe = v[:, [ref, at]] @ (np.array([1, k.conjugate() / abs(k)])[:, None] * ports)
    for count in range(max(clocks) + 1):
        for j in np.flatnonzero(np.array(clocks) == count):
            rows[j] = (v[:, ref].conj() * f[:, j]) @ v
        if count == clocks[site]:
            means = f[:, site] @ (abs(probe) ** 2)
        if count < max(clocks):
            gate = gates[count % 4]
            v, probe = gate @ v, gate @ probe
    assert abs(beat.signal(means)) ** 2 / 4 > 0.08
    assert abs(abs(beat.signal(means)) ** 2 / 4 - abs(rows[site, at]) ** 2) < 1e-10
    return lam, rows, at, means, launch[positive].sum(0), price


def kernel(lam, coeff, at):
    """G(x)=H(x)+i ww†/(x0-x), with exactly one isolated wave removed."""
    y = np.r_[lam, lam.conj()]
    strength = 1j * np.r_[lam, -lam.conj()]
    c = np.column_stack((coeff, coeff.conj()))
    x0, w = 1 / lam[at], coeff[:, at]
    y, strength, c = [np.delete(v, at, axis=-1) for v in (y, strength, c)]
    gap = abs(1 - x0 * y)
    assert gap.min() > 0.001

    def regular(x):
        return (c * (strength / (1 - x * y))) @ c.conj().T

    h = regular(x0)
    aug = np.block([[h, w[:, None]], [w[None, :].conj(), np.zeros((1, 1))]])
    q = np.linalg.inv(aug)
    assert np.linalg.norm(q @ aug - np.eye(9)) < 1e-10
    top = q[:8, :8]
    assert np.linalg.norm(top @ w) < 1e-10
    # Entrywise majorant of the inverse change over the full calibration disk.
    g = np.zeros((9, len(y) + 1), complex)
    g[:8, :-1], g[8, -1] = c, 1
    t = np.r_[RADIUS / (gap * (gap - RADIUS)), RADIUS]
    left = abs(q @ g) * t
    d = left @ abs(g.conj().T)
    basis = np.linalg.solve(np.eye(9) - d, np.ones(9))
    assert min(basis) > 0 and max((d @ basis) / basis) < 0.999
    err = np.linalg.solve(np.eye(9) - d, left @ abs(g.conj().T @ q))[:8, :8]
    assert min(err.ravel()) >= 0
    x = x0 * (1 - 1e-6)
    full = regular(x) + 1j * np.outer(w, w.conj()) / (x0 - x)
    close = np.linalg.inv(full)
    assert np.max(abs(close - top) - err) < 0
    return top, err, min(gap), np.linalg.norm(full, 2), np.linalg.norm(close, 2)


def ratios(v):
    out = []
    for a in (0, 2):
        b, c, d, e = [v[i + a, j + a] for i, j in field.EDGES]
        out.append(b * c / (d * e))
    return np.array(out)


def read(mounted=False):
    result = s.wiring(mounted)
    data = []
    for module in (m, beat, action.cal):
        raw = Path(module.__file__).with_suffix(".json").read_bytes()
        block = json.loads(raw)
        assert all(block[k] == v for k, v in s.wiring(False).items())
        result[module.__name__.split(".")[-1] + "_sha256"] = sha256(raw).hexdigest()
        data.append(block)
    result.update(unit=UNIT, mean_unit=s.UNIT, radius=230)
    for name, companion, site in (("N", 4, 2), ("P", 5, 1)):
        measured = data[1][name]["stops"]
        angles = [beat.signal(r["positive"]) for r in measured[:2]]
        target = np.angle(angles[1] / angles[0])
        lam, c, at, means, positive, price = chart(
            companion, data[0][name]["phase"] / s.UNIT, target, site
        )
        assert max(abs(positive - np.asarray(measured[0]["positive"]) / s.UNIT)) < 1e-8
        assert max(abs(price - np.asarray(data[0][name]["duration"]) / s.UNIT)) < 1e-8
        assert abs(np.angle(lam[at]) + target) < 1e-8
        # Compare to every previously measured B_n through n=9.
        b = field.align(data[2][name]["response"]) / s.UNIT
        parity = 1 - np.arange(8) % 2
        for k in range(1, 7):
            n = 2 * k - 2 + parity[:, None] - parity
            i, j = np.where((n >= 0) & (n < len(b)))
            response = -2 * ((c * lam**k) @ c.conj().T).imag
            assert np.max(abs(response[i, j] - b[n[i, j], i, j])) < 1e-8
            if k == 1:
                assert np.max(abs(response[n < 0])) < 1e-8
        top, err, gap, peak, regular = kernel(lam, c, at)
        q = ratios(top)
        assert max(abs(q.imag)) < 1e-8
        guard = [
            abs(top[i + a, j + a]) - err[i + a, j + a]
            for a in (0, 2)
            for i, j in field.EDGES[2:]
        ]
        assert min(guard) > 0.075
        result[name] = dict(
            cut=site,
            flux=m.record(means),
            beat=round(target * UNIT),
            gap=round(float(gap) * UNIT),
            q=np.rint(UNIT * q.real).astype(int).tolist(),
            min_factor=round(float(min(guard)) * UNIT),
            response_norm=round(float(peak)),
            inverse_norm=round(float(regular) * UNIT),
        )
    return result


verify = s.replay("N", "P")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
