"""Same-holder beats between the two cheapest signed lines of each isolated nine."""

from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from . import nine_meter as nine

s = nine.s
STOPS = (0, 1, 13)
PHASES = np.array([1, -1, 1j, -1j])


def lines(g, companion):
    """Order by four-count duration, leaving the tenth holder in the chart."""
    ids = np.repeat(g.data[0][:, 9] == companion, 5)
    steps = [g.layer(layer)[ids][:, ids] for layer in nine.LAYERS]
    u = steps[3] @ steps[2] @ steps[1] @ steps[0]
    a = u * (0.5 - 0.1355j)
    _, v = eigh((a + a.conj().T).toarray(), driver="evd")
    end = u @ v
    z = np.einsum("ij,ij->j", v.conj(), end)
    z /= abs(z)
    err = np.linalg.norm(end - v * z, axis=0) + 1.1e-10
    gap = np.min(abs(z[:, None] - z) + np.eye(len(z)), axis=0)
    ratio = err / gap
    assert max(ratio) < 0.005
    prices = np.zeros(len(z))
    x = v
    for layer, step in zip(nine.LAYERS, steps, strict=True):
        h = g.generator(layer)[ids][:, ids]
        prices += np.einsum("ij,ij->j", x.conj(), h @ x).real
        x = step @ x
    i, j = np.argsort(prices)[:2]
    assert prices[i] + 0.3 < prices[j]
    assert max(ratio[[i, j]]) < 6e-8
    assert min(np.delete(prices - 70 * ratio - 1e-8, [i, j])) > prices[j] + 0.06
    pair = np.zeros((len(ids), 2), complex)
    pair[ids] = v[:, [i, j]]
    return pair.reshape(-1, 5, 2), prices[[i, j]]


def signal(rates):
    a, b, c, d = rates
    return complex(a - b, c - d)


def panel(g, companion):
    stock, _, _, cuts = g.data
    tr = [(np.eye(5) + h - 1j * (np.eye(5) - h)) / 2 for h in g.signs]
    gates = [s.p.e.m.gate(k, g.data, tr) for k in range(8)]
    electric = (cuts**2).sum(1) / 108
    drift = np.exp(-1j * electric)[:, None, None]
    pair, prices = lines(g, companion)
    mask = stock[:, 5] == 1
    # Set each pair's launch phase by maximizing the local positive rate at zero.
    a, b = pair[mask].reshape(-1, 2).T
    z = np.vdot(a, b)
    assert abs(z) > 0.13
    pair[:, :, 1] *= np.conj(z) / abs(z)
    ports = np.vstack((np.ones(4), PHASES)) / np.sqrt(2)
    rows = []
    cost = np.zeros(2)
    for n in range(STOPS[-1] + 1):
        if n in STOPS:
            row = {}
            for site, label, name in [(5, 1, "positive"), (2, 5, "lower")]:
                t = pair[stock[:, site] == label].reshape(-1, 2)
                row[name] = nine.record((abs(t @ ports) ** 2).sum(axis=0))
                row[name + "_single"] = nine.record((abs(t) ** 2).sum(axis=0))
            rows.append(row)
        if n == STOPS[-1]:
            break
        for links in nine.LAYERS:
            if n == 0:
                x = pair.reshape(-1, 2)
                cost += electric @ (abs(pair) ** 2).sum(axis=1)
                for k in links:
                    cost += np.pi / 8 * (abs(x - g.gates[k][0] @ x) ** 2).sum(axis=0)
            pair *= drift
            for k in links:
                gates[k](pair)
    np.testing.assert_allclose(cost, prices, rtol=0, atol=1e-11)
    return dict(price_yes=nine.record(cost / 32), stops=rows)


def read(mounted=False):
    chart = s.wiring(mounted)
    guide = nine.guide(False)
    return dict(
        **chart,
        floor_sha256=sha256(
            Path(nine.floor.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
        unit=s.UNIT,
        active=[list(layer) for layer in nine.LAYERS],
        sweeps=list(STOPS),
        N=panel(guide, 4),
        P=panel(guide, 5),
    )


verify = s.replay("N", "P")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
