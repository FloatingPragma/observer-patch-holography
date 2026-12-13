"""Compare a successful split with and without the central exchange."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_13 import fragment_meter as f
from ..row_13.reader import measure, probes
from . import mean_floor as floor
from ..row_13.joint_rates import replay

UNIT = 10**13
DELAY = 17
PAIR = np.array([[0, 0, 0, 1, -1j, 0], [0, 0, 0, 1, 1j, 0]]) / np.sqrt(2)


def source(mounted):
    data = Path(f.e.__file__).with_suffix(".json").read_bytes()
    raw = json.loads(data)
    chart = f.e.m.route(12, mounted)
    assert all(raw[k] == v for k, v in chart.items())
    assert raw["manifest"] == f.e.m.source(mounted)[0]["manifest_sha256"]
    assert chart["layers"] == list(map(list, f.LAYERS))
    record = next(v for v in raw["release"] if v["count"] == 20)
    return (
        f.e.decode(record["fragment_block"]),
        dict(**chart, manifest=raw["manifest"], escape_sha256=sha256(data).hexdigest()),
    )


def returns(m, joined):
    """Evolve six successful outputs, retaining their unconditioned amplitudes."""
    data, spaces, ids = f.e.m.sector(12)
    _, price, _, split = f.e.setup(data, spaces, ids)
    swaps, d = f.e.projection()
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    gates = [f.e.m.gate(k, data, turns) for k in range(11)]
    v = np.zeros((len(price), 5, 6), complex)
    v[split] = d[None, :, None] * m[:, None, :]
    phase = np.exp(-1j * price / 108)[:, None, None]
    for j in range(1, floor.N):
        for contacts in f.LAYERS:
            v *= phase
            for k in contacts:
                if joined or k != 5:
                    gates[k](v)
        if j == 1 or joined or j == DELAY:
            yield m.conj().T @ np.einsum("nak,a->nk", v[split], d)
        if not joined and j == DELAY:
            break
    flat = v.reshape(-1, 6)
    np.testing.assert_allclose(flat.conj().T @ flat, m.conj().T @ m, atol=1e-14, rtol=0)


def rates(g, u, v):
    """Split success and three joint plus rates. Count missed returns too."""
    bank = [g]
    for z in (u, -1j * u, v):
        bank.append((2 * g + z + z.conj().T) / 4)
    p = measure(np.array(bank))
    assert np.all((p >= 0) & (p <= p[0]))
    return np.rint(UNIT * p).astype(int).tolist()


def means(m, u):
    """Independent duration means and the joined quadratures on two inputs."""
    _, p, i, _ = f.half(True)
    _, q, j, _ = f.half(False)
    cost = np.kron(p[np.ix_(i, i)], np.eye(4)) + np.kron(np.eye(4), q[np.ix_(j, j)])
    y = m @ PAIR.T
    success = np.sum(abs(y) ** 2, axis=0)
    price = np.sum(y.conj() * (cost @ y), axis=0).real
    z = np.diagonal(PAIR.conj() @ u @ PAIR.T, axis1=1, axis2=2)
    p = np.stack(
        [success, price / 20, *((success + z.real) / 2), *((success + z.imag) / 2)]
    )
    assert p.shape == (2 * floor.N, 2) and np.all((p >= 0) & (p <= p[0]))
    return np.rint(UNIT * p).astype(int).tolist()


def isolated(m):
    """Blank comparison. The last contact is always an electric wait."""
    a, p, i, _ = f.half(True)
    c, q, j, _ = f.half(False)

    def product(left, right):
        matrix = np.kron(left[np.ix_(i, i)], right[np.ix_(j, j)])
        return m.conj().T @ matrix @ m

    def characteristic(h):
        costs, basis = np.linalg.eigh(h)
        return (basis * np.exp(-1j * costs)) @ basis.conj().T

    u = np.stack(
        [
            product(np.linalg.matrix_power(a, k), np.linalg.matrix_power(c, k))
            for k in range(1, floor.N)
        ]
    )
    bank = means(m, u)
    h = product(characteristic(p), characteristic(q))
    g = m.conj().T @ m
    rates = measure(np.stack([g + h, g - 1j * h])) / 2
    return dict(pair=bank, cost_ports=np.rint(UNIT * rates).astype(int).tolist())


def read(mounted=False):
    m, info = source(mounted)
    joined = np.stack(list(returns(m, True)))
    first, last = returns(m, False)
    np.testing.assert_allclose(first, joined[0], atol=1e-14, rtol=0)
    g = m.conj().T @ m
    return dict(
        **info,
        unit=UNIT,
        split_count=20,
        records_per_sweep=4,
        delay=DELAY,
        launches=len(probes()),
        one=rates(g, joined[0], first),
        comparison=rates(g, joined[DELAY - 1], last),
        pair=means(m, joined),
        isolated=isolated(m),
        rest_mass=None,
    )


verify = replay("one", "comparison", "pair", "isolated")


if __name__ == "__main__":
    f.e.cli(read, __file__, verify=verify)
