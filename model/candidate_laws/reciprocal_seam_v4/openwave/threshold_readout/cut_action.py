"""A discrete quadratic action for same-parity cuts on a stationary preparation."""

import numpy as np
from scipy.linalg import eigh

from . import nine_scale as cal

m = cal.m
s = m.s
DRIVE = {0: [1, 2, -1, 0], 1: [0, -1, -1, 1], 3: [-1, 0, 1, 1]}
STOPS = (0, 1, 2, 3, 4, 7, 12)
EPS = 1.0e-5


def starts(cuts):
    return [next(n for n in range(12) if cal.clock(n)[i] == 1 - i % 2) for i in cuts]


def modes(c):
    g = s.Guide()
    keep = np.repeat(g.data[0][:, 9] == c, 5)
    E = np.repeat(g.data[-1][:, :8], 5, axis=0)[keep]
    v, z0, _ = m.bank(c)
    x = v[keep]
    gates = [g.layer(links)[keep][:, keep] for links in m.LAYERS]
    u = gates[3] @ gates[2] @ gates[1] @ gates[0]
    a = (0.5 + 0.151j) * u
    _, b = eigh((a + a.conj().T).toarray(), driver="evd")
    end = u @ b
    z = np.einsum("ij,ij->j", b.conj(), end)
    z = z / abs(z)
    assert np.linalg.norm(end - b * z, axis=0).max() < 1e-7
    assert np.linalg.norm(b.conj().T @ b - np.eye(len(b))) < 1e-10
    # Move the eight local insertions to a common input chart.
    count = starts(range(8))
    coeff = np.zeros((8, len(z)), complex)
    steps = []
    for n in range(max(count) + 1):
        for i, idx in enumerate(count):
            if n == idx:
                y = E[:, i] * x
                for step in reversed(steps):
                    y = step.conj().T @ y
                coeff[i] = y.conj() @ b
        steps.append(gates[n % 4])
        x = steps[-1] @ x
    d = -np.angle(z / z0)
    h = (
        np.stack([coeff.real, coeff.imag], axis=2)
        * np.sqrt(2 * abs(np.sin(d)))[None, :, None]
    )
    return d, h


def action(d, h, drives):
    # Each entry is a two-component real normal coordinate.
    current = np.zeros((len(d), 2))
    previous = current.copy()
    sign = np.sign(np.sin(d))[:, None]
    coef = 2 * np.cos(d)[:, None]
    for j in drives:
        yield np.einsum("imq,mq->i", h, current)
        source = np.einsum("i,imq->mq", j, h)
        previous, current = current, coef * current - previous + sign * source


def native(c, cuts, drives):
    # Probe the train and its negative on copies. No record within the train.
    g = s.Guide()
    f = g.data[-1][:, cuts]
    local = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in g.signs]
    gates = [s.p.e.m.gate(k, g.data, local) for k in range(8)]
    drift = np.exp(-1j * g.d.sum(1))
    x = np.repeat(m.bank(c)[0].reshape(-1, 5, 1), 2, axis=2)
    count = starts(cuts)
    record = np.full((len(drives), 4, 2), np.nan)
    for n in range(max(count) + 4 * (len(drives) - 1) + 1):
        for i, a in enumerate(count):
            k, r = divmod(n - a, 4)
            if r == 0 and 0 <= k < len(drives):
                record[k, i] = f[:, i] @ (abs(x) ** 2).sum(1)
                x *= np.exp(
                    1j * f[:, None, i, None] * EPS * drives[k, i] * np.array([1, -1])
                )
        x *= drift[:, None, None]
        for k in m.LAYERS[n % 4]:
            gates[k](x)
    assert np.isfinite(record).all()
    return record


def panel(c):
    d, h = modes(c)
    rows = []
    drive = np.array([DRIVE.get(k, [0] * 4) for k in range(max(STOPS) + 1)]) / 2
    for p in (0, 1):
        cuts = np.arange(p, 8, 2)
        pred = np.array(list(action(d, h[cuts], drive)))
        rates = native(c, cuts, drive)
        assert np.max(abs(pred - (rates[:, :, 0] - rates[:, :, 1]) / (2 * EPS))) < 1e-6
        rows.append(
            dict(
                predicted=m.record(pred[list(STOPS)]),
                reports=np.rint(rates[list(STOPS)] * 1e12).astype(int).tolist(),
            )
        )
    return rows


def read(mounted=False):
    return dict(
        **s.wiring(mounted),
        stops=list(STOPS),
        twice_source={str(k): v for k, v in DRIVE.items()},
        unit=s.UNIT,
        probe_unit=10**12,
        N=panel(4),
        P=panel(5),
    )


verify = s.replay("N", "P")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
