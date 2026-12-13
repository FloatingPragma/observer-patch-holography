"""One central electric impulse, with the same later charge-pair reader."""

from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from . import relative_profile as r
from ..row_13 import escape as e
from ...research.tie_code import path

LOOP = [1557804352, 1557804355, 1557804353, 1557804866, 1557804867, 1557804864]
STOPS = (52, 56, 64, 66)
FIELDS = np.arange(-6, 7)


def bypass(chart, mounted):
    raw = (e.m.camera.HERE.parents[1] / "row_04/phase-aperture.json").read_bytes()
    pin = sha256(raw).hexdigest()
    assert pin == path.PINS["phase-aperture"]
    graph = {
        (i, j): (rank, a, b, f)
        for i, j, rank, a, b, f in json.loads(raw)["gateways"]
        if rank
    }
    assert LOOP[0] == chart["holders"][6] and LOOP[-1] == chart["holders"][5]
    assert not set(LOOP[1:-1]) & set(chart["holders"])
    assert all(tuple(sorted(edge)) in graph for edge in pairwise(LOOP))
    if mounted:
        test = path.closed_rims.enroll(
            path.MANIFEST.parent.parent / "level202-r7904", list(pairwise(LOOP))
        )
        for i, j, _, _, rank, a, b, f in test[
            "oriented_gates_owner_peer_slots_rank_receipts_flux"
        ]:
            expected = (rank, a, b, f) if i < j else (rank, b, a, -f)
            assert graph[min(i, j), max(i, j)] == expected
    return pin


def advance(data, layers):
    swaps, _ = e.projection()
    turns = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in swaps]
    ops = [e.m.gate(i, data, turns) for i in range(11)]
    phase = np.exp(-1j * (data[3] ** 2).sum(1) / 108)[:, None, None]

    def run(x, n):
        for t in range(n):
            x *= phase
            for k in layers[t % 4]:
                ops[k](x)
        return x

    return run


def score(g):
    like = np.array(g["like"])
    unlike = np.array(g["unlike"])
    gap = (5 * unlike - 2 * like) / 42
    return dict(
        radius_gap=float(gap @ (r.LAGS**2)),
        broad_excess=float(
            2
            * (like - 3 * unlike + (like + unlike) / 7)
            @ (np.cos(np.pi * r.LAGS / 6) - 1)
            / 9
        ),
    )


def observe(p, read):
    v = read @ p
    g = dict(pass_rate=float(v[0]), like=v[1::2].tolist(), unlike=v[2::2].tolist())
    return dict(**g, **score(g))


def experiment(run, x, field, rows, weights):
    # Keep columns separate by the electric report *before* the impulse.
    # Evolve small batches through the same subsequent fourteen visits.
    np.testing.assert_array_equal(np.unique(field), FIELDS)
    output = {t: [] for t in STOPS}
    for group in np.array_split(FIELDS, 4):
        y = x[:, :, None] * (field[:, None, None] == group)
        previous = 52
        for t in STOPS:
            run(y, t - previous)
            previous = t
            output[t].append(y[rows])
    report = {}
    for t, pieces in output.items():
        arms = np.concatenate(pieces, axis=2)

        def sharp(x):
            return (abs(x) ** 2).sum(axis=(1, 2))

        marked = sharp(arms)
        settings = dict(marked=observe(marked, weights))
        for sign, name in [(-1, "minus"), (0, "off"), (1, "plus")]:
            # Recombine all 13 possible central readings, dropping a scalar.
            prob = sharp((arms @ np.exp(-1j * sign * FIELDS / 54))[:, :, None])
            if t == 52:
                np.testing.assert_allclose(prob, marked, rtol=0, atol=1e-14)
            settings[name] = observe(prob, weights)
        report[str(t)] = settings
    return report


def read(mounted=False):
    raw = Path(r.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    chart = e.m.route(12, mounted)
    manifest = e.m.source(mounted)[0]["manifest_sha256"]
    assert (
        all(prior[k] == val for k, val in chart.items())
        and prior["manifest"] == manifest
    )
    pin = bypass(chart, mounted)
    data, spaces, ids = e.m.sector(12)
    w, _, _, cuts = data
    v, _, _, floor = e.setup(data, spaces, ids)
    x = v[:, :, 3:] @ e.m.ARMS["left"]
    del v
    run = advance(data, chart["layers"])
    x = run(x[:, :, None], 52)[:, :, 0]
    field = cuts[:, 5]
    rows = r.a.layouts(data, 1).ravel()
    weights = np.array(list(r.weights(cuts[rows]).values()))
    launched = experiment(run, x, field, rows, weights)
    for t in ("52", "64"):
        g = prior["series"][t]["unfiltered"]
        expected = (
            np.array(
                [g[key][1] + g[key][2] - g[key][7] for key in r.weights(cuts[rows])]
            )
            / r.UNIT
        )
        y = launched[t]["off"]
        vals = [y["pass_rate"], *np.column_stack((y["like"], y["unlike"])).ravel()]
        np.testing.assert_allclose(vals, expected, atol=1.6e-10, rtol=0)
    # Introduce a specified minimum-price pair of separated determinants at 40.
    j = np.flatnonzero(floor)[0]
    z = np.zeros_like(x)
    z[j] = e.projection()[1]
    run(z[:, :, None], 12)
    split = experiment(run, z, field, rows, weights)
    run(z[:, :, None], 40)
    same_age = experiment(run, z, field, rows, weights)
    return dict(
        manifest=manifest,
        **chart,
        relative_profile_sha256=sha256(raw).hexdigest(),
        return_path=LOOP,
        aperture_sha256=pin,
        launch="P left",
        signed=launched,
        split_word=w[j].tolist(),
        split_at_40=split,
        split_at_0=same_age,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
