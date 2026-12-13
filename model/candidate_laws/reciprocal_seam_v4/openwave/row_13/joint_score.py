"""Cross-return ports for the coherent sum of central and flagged split spaces."""

from hashlib import sha256
import json
from pathlib import Path
import numpy as np

from . import split_phase as sp
from . import phase_witness as pw

e = sp.e
UNIT = 10**10
SOURCE = Path(sp.__file__).with_suffix(".json")


def transposed(k, data, turns):
    w = data[0]
    stay, move, swap = e.m.release.block(k, e.m.RATE, *data)
    i = np.flatnonzero(w[:, k] != w[:, k + 1])
    left, right = stay[i, :, None], move[i, :, None]
    ranks = (w[:, :k] == 1).sum(1)
    cc = (w[:, k] == 1) & (w[:, k + 1] == 1)
    groups = [(np.flatnonzero(cc & (ranks == j)), t.T) for j, t in enumerate(turns)]

    def apply(v):
        v[i] = left * v[i] + right * v[swap[i]]
        for ix, t in groups:
            if ix.size:
                v[ix] = t @ v[ix]

    return apply


def record(mounted=False):
    raw = SOURCE.read_bytes()
    prior = json.loads(raw)
    chart = e.m.route(12, mounted)
    assert all(prior[k] == v for k, v in chart.items())
    assert prior["manifest"] == e.m.source(mounted)[0]["manifest_sha256"]
    data, spaces, ids = e.m.sector(12)
    w = data[0]
    _, cost, _, floor = e.setup(data, spaces, ids)
    high = sp.gap.masks(w)["balanced_vacancy"] & (cost > 12)
    _, w0, source, _, _, d, _ = next(e.stops(mounted, "release", (20,)))
    np.testing.assert_array_equal(w, w0)
    x = d @ source[high]
    base = x.conj().T @ x
    assert sp.bank(base) == prior["higher"]
    del source
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in e.m.colour()]
    phase = np.exp(-1j * cost / 108)[:, None, None]
    banks = []
    for reverse in [False, True]:
        v = np.zeros((len(w), 5, 6), complex)
        v[high] = d[None, :, None] * (x.conj() if reverse else x)[:, None, :]
        gates = [
            (transposed if reverse else e.m.gate)(k, data, turns) for k in range(11)
        ]
        bank = []
        for sweep in range(20):
            for layer in chart["layers"][::-1] if reverse else chart["layers"]:
                if not reverse:
                    v *= phase
                for k in layer[::-1] if reverse else layer:
                    gates[k](v)
                if reverse:
                    v *= phase
            h = (x.T @ (d @ v[high])).T if reverse else x.conj().T @ (d @ v[high])
            for j, z in enumerate((1, -1j)):
                reads = sp.bank((base + z * h) / 2)
                assert (
                    np.max(np.abs(np.subtract(reads, prior["plus"][2 * sweep + j])))
                    <= 1
                )
            t = d @ v[floor]
            if reverse:
                t = t.conj()
            # Joint successes. Both input arms have probability half and
            # each includes its own preparation filter.
            for z in (1, -1j):
                plus = (1 + base.diagonal().real[None, :] + 2 * (z * t).real) / 4
                bank.append(np.rint(UNIT * plus).astype(int).tolist())
        banks.append(bank)
    return dict(
        manifest_sha256=prior["manifest"],
        split_phase_sha256=sha256(raw).hexdigest(),
        phase_price_sha256=sha256(pw.SOURCE.read_bytes()).hexdigest(),
        unit=UNIT,
        forward=banks[0],
        adjoint=banks[1],
    )


SCALE = 4 * 10**11


def decode(readings):
    h = np.diag(np.asarray(readings[:6], dtype=np.int64)).astype(complex)
    i, j = np.triu_indices(6, 1)
    x = np.asarray(readings[6:]).reshape(-1, 2)
    h[i, j] = (x[:, 0] - 1j * x[:, 1]) - (1 - 1j) * (h[i, i] + h[j, j]) / 2
    h[j, i] = h[i, j].conj()
    return h * (SCALE // sp.UNIT)


def constraints(report):
    """Unnormalised quadratures in the frame [C, D, 4X]."""
    prior = json.loads(SOURCE.read_bytes())
    first = json.loads(pw.SOURCE.read_bytes())
    assert report["split_phase_sha256"] == sha256(SOURCE.read_bytes()).hexdigest()
    assert report["phase_price_sha256"] == sha256(pw.SOURCE.read_bytes()).hexdigest()
    assert (
        first["unit"] == pw.UNIT and prior["unit"] == sp.UNIT and report["unit"] == UNIT
    )
    a, b = pw.calibrated(first["sweep_ports"])
    original = (a + 1j * b) * (SCALE // (2 * pw.UNIT))
    base = decode(prior["higher"])
    high = 2 * np.array([decode(row) for row in prior["plus"]]) - base

    def cross(which):
        bank = np.asarray(report[which]) * (4 * SCALE // UNIT)
        data = (bank - SCALE - base.diagonal().real) / 2
        return data[::2] + 1j * data[1::2]

    u, v = cross("forward"), cross("adjoint")
    t = np.stack([(u + v) / 2, (u - v) / (2j)], axis=1).reshape(40, 16, 6)
    h = np.zeros((41, 28, 28), complex)
    h[:-1, :6, :6] = original[:, :6, :6]
    h[:-1, 6:22, 6:22] = -original[:, 6:, 6:]
    h[:-1, 22:, 22:] = -16 * high
    h[:-1, 6:22, 22:] = -4 * t
    h[:-1, 22:, 6:22] = -4 * t.conj().transpose(0, 2, 1)
    h[-1, :6, :6] = np.eye(6) * SCALE
    h[-1, 6:22, 6:22] = -np.eye(16) * SCALE
    h[-1, 22:, 22:] = -16 * base
    assert np.array_equal(h, h.conj().transpose(0, 2, 1))
    return h


def verify(report):
    h = constraints(report)
    assert np.max(abs(h)) < 2**50
    a, b = [z.astype(np.int64) for z in (h.real, h.imag)]
    assert np.array_equal(a + 1j * b, h)
    # Only a proposal uses floating point. All comparisons below use exact integers.
    x, y = pw.candidate(a * (2 * pw.UNIT / SCALE), b * (2 * pw.UNIT / SCALE))
    g = np.concatenate((a, b), axis=2).reshape(len(a), -1).astype(object)
    pw.positive(g @ g.T - (21 * SCALE // 1000) ** 2 * np.eye(len(g), dtype=object))
    pw.positive(pw.hermitian(x, y) - (95 * pw.DEN // 10000) * np.eye(56, dtype=int))
    norm = x * x + y * y
    assert norm.sum() < (13 * pw.DEN) ** 2
    assert norm[:6, :6].sum() < (7 * pw.DEN) ** 2
    assert norm[6:22, 6:22].sum() < (3 * pw.DEN) ** 2
    r = g @ np.concatenate((x, y), axis=1).reshape(-1)
    assert r @ r < (SCALE * pw.DEN // 10**6) ** 2
    # Frobenius perturbations in millionths. See joint_score.md.
    for d, limit in [(6, 8), (16, 21)]:
        assert 20 * d * d * 8 < (10 * limit) ** 2
    # In billionths for X,X (16*9), D,X (4*4), and the X,X metric.
    assert 40 * (36 * 144**2 + 192 * 16**2) + 36 * 48**2 < 5800**2
    assert (10 * (1 + 7 * 8 + 3 * 21) + 13 * 58) * 1000 < 95 * (21000 - 35)
    return True


def read(mounted=False):
    report = record(mounted)
    verify(report)
    return report


if __name__ == "__main__":
    e.cli(read, __file__)
