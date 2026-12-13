"""Lift the prepared nines, restoring the final edge on the full ten-holder sector."""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np
from scipy.sparse import diags, eye
from scipy.sparse.linalg import expm_multiply

from ... import dynamics
from . import nine_meter as n


def lift():
    """Intertwine the five singlet coordinates with all 90 literal colour orders."""
    words = np.array(sorted(set(permutations((1, 1, 2, 2, 3, 3)))))
    stride = 4 ** np.arange(5, -1, -1)
    codes = words @ stride
    swaps = [
        codes.searchsorted(
            codes + (words[:, i + 1] - words[:, i]) * (stride[i] - stride[i + 1])
        )
        for i in range(5)
    ]

    def epsilon(a, b, c):
        return (b - a) * (c - a) * (c - b) / 2

    first = epsilon(*words[:, :3].T) * epsilon(*words[:, 3:].T) / 6
    signs, det = n.s.p.e.projection()
    small, big = [det], [first]
    for v, w in zip(small, big, strict=True):
        for s, p in zip(signs, swaps, strict=True):
            x = s @ v
            if np.linalg.matrix_rank(np.array([*small, x]), tol=1e-10) > len(small):
                small.append(x)
                big.append(w[p])
    basis = np.linalg.solve(np.array(small), np.array(big)).T
    assert np.linalg.norm(basis.T @ basis - np.eye(5)) < 1e-12
    for s, p in zip(signs, swaps, strict=True):
        assert np.linalg.norm(basis[p] - basis @ s) < 1e-12
    return basis, words


def full(chart):
    path = chart["holders"]
    order = np.argsort(chart["priorities"])
    labels = (1, 1, 2, 2, 3, 3, 4, 4, 5, 5)
    q = np.array(dynamics.CHARGE_THIRDS)
    sector = dynamics.Sector(
        [(path[k], path[k + 1]) for k in order],
        dict(zip(path, labels, strict=True)),
        np.cumsum(q[list(labels)])[order],
    )
    assert not any(sector.exterior) and len(sector.words) == 113400
    w = np.array(sector.words)[:, [sector.owners.index(i) for i in path]]
    fields = np.array(sector.fluxes)[:, np.argsort(order)]
    assert np.array_equal(fields, np.cumsum(q[w], axis=1)[:, :9])
    assert [order[list(k)].tolist() for k in sector.layers] == chart["layers"]
    basis, colours = lift()
    layouts, stride, codes, _ = n.s.p.e.m.sector(10)[0]
    merged = np.maximum(1, w * (w >= 4))
    layout = codes.searchsorted(merged @ stride)
    assert np.array_equal(layouts[layout], merged)
    ranks = w[w < 4].reshape(-1, 6)
    code = 4 ** np.arange(5, -1, -1)
    colour = (colours @ code).searchsorted(ranks @ code)
    assert np.array_equal(colours[colour], ranks)
    x = []
    for symmetric in (False, True):
        for companion in (4, 5):
            v = n.bank(companion, symmetric)[0].reshape(-1, 5)
            psi = (
                v[:, 0, None] * np.ones((1, 90)) / np.sqrt(90)
                if symmetric
                else v @ basis.T
            )
            x.append(psi[layout, colour])
    x = np.column_stack(x)
    assert np.linalg.norm(x.conj().T @ x - np.eye(4)) < 1e-11
    return sector, order, q[w], fields, x


def read(mounted=False):
    raw = Path(n.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(raw)
    chart = n.s.wiring(mounted)
    assert all(ref[k] == v for k, v in chart.items())
    s, order, charges, cuts, launch = full(chart)
    identity = eye(len(launch), format="csr")
    electric = diags(s.electric, format="csr")
    price = np.zeros(4)
    x = launch.copy()
    history = []
    endpoint = None
    for layer in s.layers:
        h = electric
        odd = []
        for k in layer:
            if order[k] != 8:
                h = h + dynamics.RATE * (identity - identity[s.swaps[k]])
                odd.append((abs(x - x[s.swaps[k]]) ** 2).sum(0) / 4)
        price += np.einsum("ij,ij->j", x.conj(), h @ x).real
        y = expm_multiply(-1j * h, x)
        z = y
        if 8 in order[list(layer)]:
            sw = s.swaps[order.tolist().index(8)]
            z = expm_multiply(-1j * (h + dynamics.RATE * (identity - identity[sw])), x)
            # Calibrate the unresolved relative source phase at zero delay only.
            left = z[charges[:, -1] == -3, :2]
            effect = left.conj().T @ left
            m = effect[0, 1]
            assert abs(m) > 1e-6
            endpoint = np.array([np.trace(effect).real / 2, abs(m)])
            off = z[charges[:, -1] == 1, :2]
            assert abs(np.vdot(*off.T)) < 1e-12
        rates = abs(x) ** 2
        history.append(
            dict(
                profile=n.record(rates.T @ charges / 3),
                square=n.record(rates.T @ (cuts**2)),
                odd=n.record(np.array(odd).T),
                restored=n.record(
                    [(abs(z[charges[:, -1] == q]) ** 2).sum(0) for q in (1, 0, -3)]
                ),
            )
        )
        x = y
    phase = np.einsum("ij,ij->j", launch.conj(), x)
    assert np.linalg.norm(x - launch * phase) < 1e-10
    mean, fringe = endpoint
    rel = (phase[1] * phase[0].conjugate()) ** np.asarray(ref["sweeps"])[:, None]
    ports = mean + fringe * (rel * np.array([1, -1, 1j, -1j])).real
    return dict(
        terminal_L=n.record(ports),
        manifest=chart["manifest"],
        meter_sha256=sha256(raw).hexdigest(),
        unit=n.s.UNIT,
        words=len(launch),
        duration=n.record(price),
        phase=n.record(-np.angle(phase)),
        stops=history,
    )


verify = n.s.replay("phase", "duration", "stops", "terminal_L")

if __name__ == "__main__":
    n.s.p.e.cli(read, __file__, verify=verify)
