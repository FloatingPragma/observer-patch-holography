"""Check the sign reader against unreduced free rotations on the actual route."""

import json
import numpy as np
from flint import arb, ctx
from ....chime import ports
from ....unison_loom import reader
from ....unison_reply import front
from ...elapsed import ordinary
from . import inverse, runs


def test_bound():
    r = inverse.report()
    assert r == json.loads((runs.HERE / "inverse.json").read_text())
    assert r["inventory"]["reads"] == 2239
    assert r["certificate"]["earliest_min"] > 0.999991
    assert r["certificate"]["remaining_max"] < 9e-6
    assert r["certificate"]["projection"][0] >= -444816e-12
    periodic = r["periodic"]
    assert 0.009351 < periodic["radius_ceiling"] < 0.009352
    assert set(map(int, periodic["excluded"])) == set(range(-5, 5))
    assert set(periodic["alternative"]) == {"6", "-6"}
    rows = json.loads(runs.BOOK.read_bytes())["cases"]
    assert len(rows) == 88
    assert sum(row["writes"] for row in rows.values()) == 440
    assert all(len(row["seals"]) == 20 for row in rows.values())


def test_six_intervals_and_clock_frame():
    _, home, _, (i, t, _) = next(runs.panel())
    mesh = reader.layout(i)
    turn = reader.pulses(ports.H[mesh.port], (t["lo"][0] - t["hi"][0]) / np.sqrt(12))
    gates = []
    route = [19, 5, 15, 10, 14, 19]
    for a, b in zip(route, route[1:]):
        op = turn[inverse.edge(a, b)]
        if a > b:
            op = op.conj().T
        gates.append(op @ op)

    def full(ds, clock_frame=False):
        step = ordinary.step
        y = step(ds[0])
        for j, gate in enumerate(gates, 1):
            if clock_frame:
                r = sum(ds[j:])
                gate = step(-r) @ gate @ step(r)
            y = step(ds[j]) @ gate @ y
        return y

    base = full([1, 0, 0, 0, 0, 0])
    pred = ordinary.predict(
        mesh, front._words(i)[:1], {k: t[k][:1] for k in ("lo", "hi", "lab")}
    )[home]
    assert (
        abs(abs(base[0, 0] - 1j * base[3, 3]) ** 2 / 4 - pred["p"]["nominal"]) < 1e-13
    )
    with ctx.workprec(144):
        visits, ops = inverse.factors(i, t)
        assert [v[2] for v in visits] == [8, 21, 19, 17, 28]
        assert set.intersection(*(set(i["faces"][a]) for a in route)) == {9}
        setup = inverse.model(ops)
        for ds in np.random.default_rng(0).dirichlet(np.ones(6), size=24):
            x = [ds[0] + ds[1], ds[2] + ds[3], *ds[4:]]
            y = full(ds)
            p = inverse.thresholds(setup, [arb(float(a)) for a in x])
            for j in range(4):
                raw = abs(y[0, 0] - 1j ** (j + 1) * y[3, 3]) ** 2 / 4
                assert abs(float(p[j]) - raw) < 1e-13
            np.testing.assert_allclose(full(ds, True), base, rtol=0, atol=1e-13)
    assert np.linalg.norm(base - full([1 / 6] * 6)) > 0.05

    # Independent crossing phases, extracting only the link determinant.
    # The opening angles here are all in (-pi, pi).
    alpha = (
        sum(
            np.angle(np.linalg.det(turn[e, :3, :3])) * (1 if a < b else -1)
            for a, b, e, _, _ in visits
        )
        / 6
    )
    saved = json.loads((runs.HERE / "inverse.json").read_text())
    lo, hi = saved["periodic"]["angle"]
    assert lo <= alpha <= hi
    for g, row in saved["periodic"]["alternative"].items():
        T, U, V, W = map(float, row["times"])
        op = full([T / 2, T / 2, U / 2, U / 2, V, W])
        a = op[0, 0] * np.exp(1j * (int(g) - 5) * alpha)
        for j, (low, high) in enumerate(saved["data"]):
            assert low < abs(a - 1j ** (j + 1) * op[3, 3]) ** 2 / 4 < high
