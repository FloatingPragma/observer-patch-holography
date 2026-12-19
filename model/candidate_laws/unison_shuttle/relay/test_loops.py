"""Audit the conditional route comparison from the sealed packets."""

import json
import numpy as np

from ...chime import ports
from ...unison_loom import reader
from . import loops, read
from .test_paths import Arm


def forecast(mesh, contrast, current, u, path):
    """Use prefix products and a Taylor drift, with each reading before its gain."""
    U = reader.pulses(ports.H[mesh.port], contrast / np.sqrt(12))
    E = np.zeros_like(U)
    f = current.copy()
    edges = {tuple(pair): e for e, pair in enumerate(mesh.pair)}
    for i, j in zip(path, path[1:]):
        f[u, edges[min(i, j), max(i, j)]] = np.sign(i - j)
    out = []
    for t, gain in enumerate(f):
        rate, gradient = reader.loops_and_gradient(mesh, U)
        if t > u:
            electric = E[:, :3, :3].trace(axis1=1, axis2=2).imag
            out.append(np.r_[rate.ravel(), electric])
        E += gain[:, None, None] * reader.Y - gradient / 3
        U = U @ reader.drift(E)
    return np.stack(out)


def agenda(arm, mesh, i, partners):
    """Derive local slots from prior closes and loads before predicting the witness."""
    a, b = mesh.pair.T
    delta = arm.end[i - 1, a] - arm.end[i - 1, b]
    priority = delta * arm.tape["close"][i - 1] - abs(delta) / 2
    rank = np.zeros((mesh.n, mesh.n))
    rank[a, b] = rank[b, a] = -priority
    slots = np.array(
        [sorted(peers, key=rank[h].__getitem__) for h, peers in enumerate(partners)]
    )
    np.testing.assert_array_equal(slots, arm.slots[i])
    left = (slots[a] == b[:, None]).argmax(1)
    right = (slots[b] == a[:, None]).argmax(1)
    count = np.zeros(mesh.n, int)
    loads = arm.end[i - 1].astype(float)
    means = np.empty(len(a))
    while count.min() < 3:
        ready = (count[a] == left) & (count[b] == right)
        assert ready.any()
        x, y = a[ready], b[ready]
        means[ready] = (loads[y] - loads[x]) / 2
        loads[x] = loads[y] = (loads[x] + loads[y]) / 2
        count[x] += 1
        count[y] += 1
    return means


def test_conditioned_predictions():
    reports = json.loads((loops.HERE / "loops.json").read_text())
    table = reports.copy()
    effects = json.loads((loops.HERE / "result.json").read_text())["cases"]
    witnesses = {}
    for key, s, split, info, tape in loops.jobs():
        _, name, arm = key.split("/")
        row = table.pop(key)
        # Remove all meter targets and later contrasts from the forecast input.
        stripped = dict(lab=tape["lab"], lo=tape["lo"][:1], hi=tape["hi"][:1])
        chart, d, h, u, paths = loops.hide(info, stripped, s)
        assert set(chart) == {
            "neighbors",
            "faces",
            "ballots",
            "partners",
            "level",
            "initial_loads",
        }
        obs = Arm(info, tape)
        mesh = reader.layout(chart)
        inside = np.isin(mesh.pair, s["ring"]).all(1)
        assert inside.sum() == len(s["ring"])
        check = obs.gain[: u + 21].copy()
        check[u, inside] = 0
        np.testing.assert_array_equal(h, check)
        assert paths == [p["path"] for p in s["paths"]]
        if arm.startswith("quiet"):
            # A pilot with a natural matching route duplicates a prepared arm.
            assert not s["paths"][int(arm.endswith("b"))]["swaps"]
            assert row == reports[key.replace("quiet_", "")]
            continue

        source = obs.gain.copy()
        source[u, inside] = 91
        est = read.masked(mesh, tape, source, u, s)
        for field, v in est.items():
            np.testing.assert_allclose(
                v, effects[name]["masked_" + arm][field], atol=1e-8
            )
        w = effects[name]["witness"]
        assert w["write"] == effects[name]["first_order"] <= split
        assert w["tv_floor"] == abs(w["mean_a"] - w["mean_b"]) / 2
        j = w["write"] - 1
        e = mesh.pair.tolist().index(w["pair"])
        assert agenda(obs, mesh, j, chart["partners"])[e] == w["mean_" + arm]

        a, b = [forecast(mesh, d, h, u, path) for path in paths]
        cut = split - u - 1
        # Even at the first unequal transfer the paired conditional forecasts
        # agree across arms, since this write's current has not entered yet.
        if name in witnesses:
            np.testing.assert_array_equal(witnesses.pop(name), [a[:cut], b[:cut]])
        else:
            witnesses[name] = [a[:cut], b[:cut]]
        turn = slice(u + 1, u + 21)
        y = np.c_[
            tape["rate"][turn].reshape(20, -1),
            (tape["lo"][turn] + tape["hi"][turn]) / 2,
        ]
        outside = np.r_[
            np.repeat(
                ~np.isin(np.arange(mesh.corners), np.array(chart["faces"])[s["ring"]]),
                4,
            ),
            ~np.isin(mesh.pair, s["ring"]).any(1),
        ]
        c = 4 * s["corner"]
        for group, idx in (
            ("all", slice(None)),
            ("outside", np.s_[:, outside]),
            ("before", slice(cut)),
            ("ring", np.s_[:, c : c + 4]),
        ):
            gap = np.linalg.norm((b - a)[idx]) / np.sqrt(3)
            score = (np.sum((y - b)[idx] ** 2) - np.sum((y - a)[idx] ** 2)) / (6 * gap)
            for model in ("actual", "rounded"):
                r = row[model][group]
                assert r["values"] == y[idx].size
                np.testing.assert_allclose(
                    [gap, score], [r["gap"], r["score"]], atol=1e-8, rtol=0
                )
    assert not table and not witnesses
