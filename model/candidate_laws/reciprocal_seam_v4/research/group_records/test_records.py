"""Check the classification and reproduce the conditional detector without reducing colour pairs."""

from collections import defaultdict
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm

from . import records as r
from ..contact_price.guard import allowed
from ..tie_code.study import signed, prefix
from ...runner import check
from ...openwave.row_04 import local
from ...dynamics import RATE


def test_replay():
    data = r.read()
    check(data, json.loads(Path(r.__file__).with_name("records.json").read_text()))
    assert len(data["placements"]["identified"]) == 3
    assert len(data["placements"]["ambiguous"]) == 1
    for p in (0, 1):
        w = signed(p)
        counts = defaultdict(int)
        for raw, weight in w.items():
            layout = tuple(
                next(j for j in range(3) if raw[3 * i + j] >= 4) for i in range(3)
            )
            counts[r.outcome(layout)] += weight * weight
        assert counts["identified"] == 864 and counts["ambiguous"] == 288


def test_all_boundaries():
    # Exhaustive single-edge invariance on the signed six-colour tensor.
    full = signed(0)
    first = r.word((0, 0, 0), 0, 0)
    chi = {
        tuple(t for t in w if t < 4): a
        for w, a in full.items()
        if tuple(1 if t < 4 else t for t in w) == first[:-1]
    }
    assert len(chi) == 48
    norm = sum(a * a for a in chi.values())

    def overlap(i, j):
        s = 0
        for w, a in chi.items():
            z = list(w)
            z[i], z[j] = z[j], z[i]
            s += a * chi.get(tuple(z), 0)
        return s / norm

    for i in range(5):
        assert overlap(i, i + 1) == (-1 if i % 2 == 0 else 0)
    for layout in r.LAYOUTS:
        fixed = True
        for p in (0, 1):
            for g in range(3):
                w = r.word(layout, p, g)
                c = [i for i, t in enumerate(w) if t == 1]
                for k in range(9):
                    a, b = w[k : k + 2]
                    if allowed(a, b):
                        if a != b or (
                            a == 1 and abs(overlap(c.index(k), c.index(k + 1))) != 1
                        ):
                            fixed = False
        assert fixed == (r.outcome(layout) in ("ambiguous", "identified"))
    # With weak ends, opposite interpretations can give exactly the same observed word.
    ambiguous = (0, 0, 0)
    assert r.word(ambiguous, 0, 1)[::-1] == r.word(ambiguous, 1, 1)


def test_keep_row04():
    chart = local.check_chart()
    for owner in local.ORDER:
        for colour in (2, 3):
            s = local.launch(chart, colour, owner)
            for w in s.words:
                assert all(
                    allowed(w[s.owners.index(i)], w[s.owners.index(j)])
                    for i, j in s.edges
                )
            for n in (0, 3, 37):
                a, b = [
                    local.compare(local.terminal(local.packet(s, k)))
                    for k in (n, n + 2)
                ]
                assert abs(local.score(a, b) - (0.375 if owner == 16 else 0.25)) < 1e-12
                assert sum(local.odd(a)[:2]) >= 1 / 3 - 1e-12


def test_direct():
    _, _, _, layers = r.geometry(False)
    for p in (0, 1):
        full = signed(p)
        grouped = defaultdict(list)
        for a, weight in full.items():
            grouped[tuple(min(t, 1) if t < 4 else t for t in a)].append((a, weight))
        for shape in r.LAYOUTS:
            if r.outcome(shape) != "identified":
                continue
            for g in range(3):
                w = r.word(shape, p, g)
                base = grouped[w[:-1]]
                assert len(base) == 48
                c = np.array([a for _, a in base], float)
                c /= np.linalg.norm(c)
                labels = np.array([a + (4 + p,) for a, _ in base])
                cols = np.stack(
                    [np.insert(labels, j, 0, axis=1) for j in range(11)]
                ).reshape(-1, 11)
                stride = 6 ** np.arange(10, -1, -1)
                indices = cols @ stride
                pos = {code: j for j, code in enumerate(indices)}
                assert len(pos) == 528
                flux = np.array([prefix(row)[1:-1] for row in cols])
                phase = np.exp(-1j * (flux**2).sum(axis=1) / 108)
                u = np.zeros(528, complex)
                u[:48] = c
                ops = []
                for k in range(10):
                    a, b = cols[:, k], cols[:, k + 1]
                    y = indices + allowed(a, b) * (b - a) * (stride[k] - stride[k + 1])
                    move = np.array([pos[i] for i in y])
                    df = flux[move, k] ** 2 - flux[:, k] ** 2
                    stay = np.empty(528, complex)
                    send = np.empty_like(stay)
                    for d in np.unique(df):
                        h = RATE * np.array([[1, -1], [-1, 1]]) + np.diag([0, d / 108])
                        stay[df == d], send[df == d] = expm(-1j * h)[:, 0]
                    ops.append((move, stay, send))
                ref = r.motion(w, layers)
                for n in range(max(r.COUNTS) + 1):
                    if n in r.COUNTS:
                        col = u.reshape(11, 48)
                        np.testing.assert_allclose(
                            np.outer(col @ c, c), col, atol=2e-12, rtol=0
                        )
                        dist = (abs(col) ** 2).sum(axis=1)
                        signal = []
                        for row in cols[::48]:
                            i = np.flatnonzero(row)[4]
                            signal.append(sum(r.Q[z] for z in row[i - 1 : i + 2]) / 3)
                        np.testing.assert_allclose(
                            [1 - dist[0], dist[-1], dist @ signal],
                            ref[r.COUNTS.index(n)],
                            atol=3e-12,
                            rtol=0,
                        )
                    u *= phase
                    for k in layers[n % len(layers)]:
                        move, stay, send = ops[k]
                        u = stay * u + (send * u)[move]


def test_conflict():
    from . import conflict

    x = conflict.read()
    check(x, json.loads(Path(conflict.__file__).with_suffix(".json").read_text()))
    for name, obs in x["launches"].items():
        assert sum(obs["weights"]) == 3456
        assert abs(obs["minimum_loss"] - 2 / 9) < 1e-13
        # Verify the projected crossing vector vanishes on the actual tensor.
        # No assumption about the dimension of a representation is needed.
        w = {
            conflict.swap(a, 3): v
            for a, v in signed(int(name == "P")).items()
            if a[2] < 4 and a[3] < 4
        }
        assert conflict.norm(conflict.project(conflict.project(w, 0), 1)) == 0
