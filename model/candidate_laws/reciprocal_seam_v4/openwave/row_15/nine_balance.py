"""Relative stationary visit cost before and after the tenth holder rejoins."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import nine_meter as nine

s = nine.s
DELAYS = (0, 2, 4, 7)
WEIGHTS = (29, 23, 50, 29)
# N, P, their equal coherent sums at phases 1, i and -i.
SETTINGS = np.column_stack(
    (np.eye(2), np.array([[1, 1, 1], [1, 1j, -1j]]) / np.sqrt(2))
)


def rates(h):
    """Binary price meter probabilities for five actual launch choices."""
    return nine.record(np.diag(SETTINGS.conj().T @ h @ SETTINGS).real / 32)


def launches(g, gates):
    """Use the original held nines. Align P via the terminal L record at count 3."""
    x = np.column_stack([nine.bank(c)[0] for c in (4, 5)])
    y = x
    for u in gates[:3]:
        y = u @ y
    a, b = y.reshape(-1, 5, 2)[g.data[0][:, 9] == 5].reshape(-1, 2).T
    c = np.vdot(a, b)
    assert abs(c) > 0.00729
    x[:, 1] *= np.conj(c) / abs(c)
    return x


def finite(g, x, gates):
    """Record local pre-visit cut squares and exchange odds on fresh copies."""
    a = x @ SETTINGS
    rows = []
    for _ in range(8):
        observations = []
        for u, layer in zip(gates, s.LAYERS, strict=True):
            square = (g.data[-1][:, :9] ** 2).T @ (abs(a.reshape(-1, 5, 5)) ** 2).sum(1)
            odds = [(abs(a - g.gates[k][0] @ a) ** 2).sum(0) / 4 for k in layer]
            observations.append(dict(square=nine.record(square), odd=nine.record(odds)))
            a = u @ a
        rows.append(observations)
    return rows


def spectrum(g, x, gates):
    """All 6,300 lines, batched. Record both the entire cost and its edge 8 part."""
    gens = [g.generator(layer) for layer in s.LAYERS]
    e8 = np.repeat(g.d[:, 8], 5)
    blocks = []
    for _, a, y in g.basis():
        for first in range(0, y.shape[1], nine.floor.BATCH):
            v = g.undo(a @ y[:, first : first + nine.floor.BATCH])
            assert abs(np.linalg.norm(v, axis=0) - 1).max() < 1e-10
            v /= np.linalg.norm(v, axis=0)
            base = v
            cost = np.zeros(v.shape[1])
            cut = np.zeros_like(cost)
            swap = np.zeros_like(cost)
            for gate, h, links in zip(gates, gens, s.LAYERS, strict=True):
                cost += np.einsum("ij,ij->j", v.conj(), h @ v).real
                cut += e8 @ (abs(v) ** 2)
                if 8 in links:
                    swap += np.pi / 8 * (abs(v - g.gates[8][0] @ v) ** 2).sum(0)
                v = gate @ v
            z = np.einsum("ij,ij->j", base.conj(), v)
            z /= abs(z)
            err = np.linalg.norm(v - base * z, axis=0)
            blocks.append((z, err, base.conj().T @ x, cost, cut, swap))
    z, err, a, cost, cut, swap = (np.concatenate(t) for t in zip(*blocks, strict=True))
    i = np.argsort(np.angle(z))
    d = abs(z[i] - np.roll(z[i], 1))
    gap = np.empty_like(d)
    gap[i] = np.minimum(d, np.roll(d, -1))
    ratio = (err + 1.1e-10) / gap
    assert len(z) == 6300 and min(gap) > 1.6e-7 and max(ratio) < 0.005
    eps = 1.422 * ratio + 1e-10
    size = np.linalg.norm(a, axis=1)

    def compressed(prices, origin):
        centered = prices - origin
        bound = (65 * ratio + 1e-8) @ (size + eps) ** 2
        bound += abs(centered) @ (eps * (2 * size + eps))
        assert bound < 0.0006
        return origin * np.eye(2) + a.conj().T @ (centered[:, None] * a)

    return compressed(cost, 7), compressed(cut, 0), compressed(swap, 1)


def read(mounted=False):
    chart = s.wiring(mounted)
    raw = Path(nine.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    assert all(prior[k] == v for k, v in chart.items())
    g = s.Guide()
    gates = [g.layer(layer) for layer in s.LAYERS]
    x = launches(g, gates)
    held = np.diag([prior[k]["duration"][0] for k in ("N", "P")]) / s.UNIT
    total, cut, swap = spectrum(g, x, gates)
    return dict(
        **chart,
        nine_sha256=sha256(raw).hexdigest(),
        unit=s.UNIT,
        delays=list(DELAYS),
        weights=list(WEIGHTS),
        launches=["N", "P", "+", "+i", "-i"],
        held=rates(held),
        stationary=rates(total),
        cut=rates(cut),
        swap=rates(swap),
        delayed=finite(g, x, gates),
    )


verify = s.replay("held", "stationary", "cut", "swap", "delayed")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
