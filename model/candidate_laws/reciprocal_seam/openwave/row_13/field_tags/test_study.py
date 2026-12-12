"""Independent incidence, pulse and placement checks."""

from fractions import Fraction as F
import json
import numpy as np
import pytest
from . import study as s


@pytest.fixture(scope="module")
def receipt():
    return json.loads((s.HERE / "result.json").read_text())


def test_four_releases(receipt):
    t, c, a, div, *_ = s.loc.src.chart(1, False)
    D = div.toarray()
    C = c.toarray()
    q = np.zeros(80)
    q[[17, 32]] = -3
    q[[33, 35, 14, 15, 29, 31]] = 1
    e = np.linalg.lstsq(D, q, rcond=None)[0]
    assert abs(e[t.seams.index((17, 19))]) < 1e-13
    for name, z in receipt["branches"].items():
        f = e.copy()
        for event, link in zip(name, s.BIRTH, strict=True):
            if event == "U":
                f[t.seams.index(link)] += 3
        v = D @ f
        assert np.allclose(
            [v[grp].sum() for grp in receipt["tags"]["groups"]], z["cuts"]
        )
        assert abs(f @ f / 18 - z["work"]) < 1e-12
        grad = np.linalg.lstsq(D, v, rcond=None)[0]
        assert abs(np.linalg.norm(grad - f) ** 2 / 18 - z["radiation"]) < 1e-12
        assert abs((grad @ grad) / 18 - z["stationary"]) < 1e-12
        fluct = []
        for i, (u, w) in enumerate(t.seams):
            diff = v[w] - v[u]
            if abs(diff) < 1e-10:
                continue
            h = f.copy()
            h[i] += diff
            fluct.append((h @ h - f @ f) / 18)
        assert abs(min(fluct) - z["first_minimum"]) < 1e-11
        assert not C[t.seams.index((17, 19))].any() and a.min() > 0
        assert int(round(v[19])) == z["companion"]
    for label in "LU":
        assert F(receipt["branches"][label + "U"]["exact"]) - F(
            receipt["branches"][label + "L"]["exact"]
        ) == F(1, 2)


def test_remote_impulse(receipt):
    t, c, a, *_ = s.loc.src.chart(1, False)
    M = c.toarray() @ np.diag(1 / a) @ c.toarray().T
    R = np.eye(len(t.seams)) - M / 9
    det = receipt["detector"]
    k = t.seams.index(tuple(det["station"]))
    h = 3 * np.eye(len(t.seams))[:, [t.seams.index(e) for e in s.BIRTH]]
    prev = h.copy()
    for expected in det["means"]:
        assert np.allclose(h[k], [expected, 0], atol=2e-13, rtol=0)
        prev, h = h, (np.eye(len(t.seams)) + R) @ h - prev
    assert det["first"] == 4 and det["count"] == 37
    assert abs(float(F(det["first_change"])) - det["means"][4]) < 1e-13
    err = 16 * det["variance"] / det["copies_per_class"] / det["change"] ** 2
    assert err < 0.01


def test_masks(receipt):
    z = receipt["bridge"]
    u = 2 * np.asarray(z["both_masks"]) - 1
    x = u[:, 0] + 1j * u[:, 1]
    assert np.allclose(x, x[0] ** np.asarray(z["waits"]), rtol=0, atol=2e-12)
    assert z["both_masks"][1][0] < 0.001 and z["both_masks"][2][0] > 0.999
    assert abs(z["opposite_linear_phase"][1] + z["both_masks"][0][1] - 1) < 1e-13
    assert z["marked"] == [0.5, 0.5]


def test_controlled_exit(receipt):
    import networkx as nx

    t, _, _, d, *_ = s.loc.src.chart(1, False)
    g = nx.Graph(t.seams)
    crew = set(sum(receipt["tags"]["groups"], []))
    q = np.zeros(80)
    q[[19, 32]] = -3
    q[list(s.TIPS)] = 1
    f = np.linalg.pinv(d.toarray()) @ q
    price = f @ f / 18
    report = receipt["positive_exit"]
    for (a, b), (n, work) in zip(
        report["path"], report["parts_and_excess"], strict=True
    ):
        f[t.seams.index((a, b))] += q[b] - q[a]
        q[a], q[b] = q[b], q[a]
        crew = {b if x == a else a if x == b else x for x in crew}
        assert np.allclose(d @ f, q)
        assert abs(f @ f / 18 - price - work) < 1e-12 and work < 0
        assert nx.number_connected_components(g.subgraph(crew)) == n
    assert n == 2 and q[19] == -3
