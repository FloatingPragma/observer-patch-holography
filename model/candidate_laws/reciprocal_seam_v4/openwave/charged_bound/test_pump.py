"""Independent word reach, full sign and switch checks."""

from itertools import combinations
import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply
from ...dynamics import Sector
from . import pump as m


def test_reach():
    layers = m.b.setup()[2][:4]
    tested = np.zeros(len(layers), int)
    for start in combinations(range(m.LO, m.HI + 1), 4):
        words = {frozenset(start)}
        for n, layer in enumerate(layers):
            for j in layer:
                if m.LO - 4 <= j <= m.HI + 4:
                    words.update(
                        [w ^ {j, j + 1} for w in words if (j in w) != (j + 1 in w)]
                    )
            possible = max(max(w) - min(w) for w in words)
            lo, hi = m.b.cone(start[0], start[-1], layers[: n + 1])
            assert possible == hi - lo
            tested[n] += 4 * (possible < 7)
    assert list(tested) == [540, 256, 180, 120]


def test_full_words():
    edges = [(1, 2), (3, 4), (5, 6), (0, 1), (2, 3), (4, 5)]
    sec = Sector(edges, dict(enumerate([1, 0, 5, 2, 0, 0, 3])), [1, -1, -1, 1, -2, -1])
    assert sec.exterior == (0,) * 7
    a = m.b.Space(0, 6)
    rng = np.random.default_rng(689)
    v = rng.normal(size=(a.size, 4, 1)) + 1j * rng.normal(size=(a.size, 4, 1))
    v /= np.linalg.norm(v)

    def expand(w):
        occ = np.flatnonzero(w)
        return v[m.b.indices(occ), list(occ).index(w.index(5)), 0] / np.sqrt(6)

    u = np.array([expand(w) for w in sec.words])
    order = np.argsort([i for i, j in edges])
    price = np.exp(-1j * a.cost / 108)

    def confirm(v, u):
        ds = m.b.RATE * np.array([1 - np.vdot(u, u[move]).real for move in sec.swaps])
        df = abs(u) ** 2 @ (np.array(sec.fluxes) ** 2) / 108
        np.testing.assert_allclose(
            m.read(a, v), (df[order], ds[order]), rtol=0, atol=1e-12
        )

    confirm(v, u)
    for layer in sec.layers:
        confirm(v * price[:, :, None], u * np.exp(-1j * sec.electric))
        plan = m.b.layers_for(a, [[edges[i][0] for i in layer]])[0]
        m.b.step(v, plan, price, 1)
        u = expm_multiply(-1j * csr_matrix(sec._generator(layer)), u)
        confirm(v, u)


def test_record():
    r = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    m.b.check(m.certificate(m.b.setup()[2]), r["certificate"])
    price = r["initial"]
    current = r["rows"][0]["current"]
    for row in r["rows"]:
        assert abs(row["current"] - current) < 1e-11
        assert abs(row["switch"] + current - row["next"]) < 1e-11
        assert (
            abs(row["gain"] - row["active"] - row["idle_phase"] - row["neighbour"])
            < 1e-11
        )
        current = row["next"]
        price += row["gain"]
        assert abs(price - row["price"]) < 1e-11
    assert r["rows"][0]["leave"] == 0 and r["rows"][1]["leave"] > 0.04
    assert r["rows"][0]["gain"] - r["rows"][0]["outside"] > 0.032
    assert abs(r["rows"][-1]["neighbour"]) < 1e-12
