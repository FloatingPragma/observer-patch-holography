"""Use one endpoint's counts to infer the two-line motion and predict a later profile."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_14 import steady_charge as charge

s = charge.s
STOPS = (0, 1, 2, 3, 7, 9, 13, 18, 27)
PROFILE_STOP = 4 * 23 + 2


def endpoint(data, x):
    return x.reshape(-1, 5, x.shape[-1])[data[0][:, 9] == 4].reshape(-1, x.shape[-1])


def read(mounted=False):
    raw = Path(charge.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    chart = s.wiring(mounted)
    assert all(prior[k] == v for k, v in chart.items())
    assert (
        prior["steady_sha256"]
        == sha256(Path(s.__file__).with_suffix(".json").read_bytes()).hexdigest()
    )
    data, vec = s.source()
    w, _, _, cuts = data
    swaps, _ = s.p.e.projection()
    turns = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in swaps]
    gates = [s.p.e.m.gate(k, data, turns) for k in range(9)]
    drift = np.exp(-1j * (cuts**2).sum(axis=1) / 108)
    private = np.array([3, -2 + 2j]) / np.sqrt(17)
    x = np.column_stack((vec @ s.probes(), vec @ private)).reshape(-1, 5, 5)
    records = []
    for n in range(4 * max(STOPS) + 1):
        if n % 4 == 0 and n // 4 in STOPS:
            y = endpoint(data, x)
            records.append(np.rint(s.UNIT * (abs(y) ** 2).sum(0)).astype(int).tolist())
        if n == PROFILE_STOP:
            triple = ((w[:, :9].reshape(-1, 3, 3) == 1).sum(2) == 2).all(1)
            tag = charge.l.receiver()
            hits = abs(x[:, :, 4] @ tag) ** 2
            outcomes = {}
            for k, name in [(4, "N"), (5, "P")]:
                joint = hits * (triple & (w[:, 9] == k))
                scores = [
                    joint.sum(),
                    joint @ (cuts[:, 4] - cuts[:, 3]),
                    joint @ (cuts[:, 6] - cuts[:, 1]),
                ]
                outcomes[name] = np.rint(s.UNIT * np.array(scores)).astype(int).tolist()
        if n < 4 * max(STOPS):
            x *= drift[:, None, None]
            for link in s.LAYERS[n % 4]:
                gates[link](x)
    return dict(
        **chart,
        unit=s.UNIT,
        charge_sha256=sha256(raw).hexdigest(),
        sweeps=list(STOPS),
        profile_count=PROFILE_STOP,
        upper=records,
        profile=outcomes,
    )


def form(rates):
    a, b, u, v = np.array(rates) / s.UNIT
    z = u - (a + b) / 2 - 1j * (v - (a + b) / 2)
    return np.array([[a, z], [z.conjugate(), b]])


def recover(table):
    """Three raw rates at one end, with known input calibrations at the same delays."""
    m = []
    y = []
    for n in (0, 9, 18):
        row = table["upper"][table["sweeps"].index(n)]
        a = form(row[:4])
        m.append([a[0, 1].real, -a[0, 1].imag, (a[0, 0] - a[1, 1]).real / 2])
        y.append(row[4] / s.UNIT - np.trace(a).real / 2)
    u, v, w = np.linalg.solve(m, y)
    rho = np.array([[1 + w, u - 1j * v], [u + 1j * v, 1 - w]]) / 2
    return rho, np.linalg.svd(m, compute_uv=False)


verify = s.replay("upper", "profile")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
