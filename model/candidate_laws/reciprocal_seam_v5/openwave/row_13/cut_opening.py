"""Measured maximal opening and the limits of squared-cut prices on the v5 nine."""

import json
from hashlib import sha256
from itertools import product

import numpy as np

from . import colour_guard as c

# Layouts in positive rank notation: 1 = positive, 4 = upper, 5 = lower.
X = (1, 5, 1, 4, 1, 1, 1, 5, 1, 4)
Y = (1, 1, 5, 4, 1, 1, 5, 1, 1, 4)
UNIT = 10**9


def geometry(words):
    positive = words[:, :9] == 1
    mobile = positive.sum(1) == 6
    centres = np.nonzero(positive[mobile])[1].reshape(-1, 6)
    spacing = np.zeros(len(words), dtype=int)
    spacing[mobile] = np.diff(centres, axis=1)[:, 1::2].sum(1)
    groups = (positive.reshape(-1, 3, 3).sum(2) == 2).all(1)
    return spacing, groups & (spacing == 5)


def floors(e, spacing):
    u = (e**2).sum(1)
    sums = e.sum(1)
    # The optimal integer offset never exceeds six in magnitude.
    v = np.min([u + 2 * f * sums + 9 * f * f for f in range(-6, 7)], axis=0)
    return [
        [int(cost[spacing == k].min()) for k in (2, 3, 4, 5)]
        for cost in (u, v, 9 * u - sums * sums)
    ]


def sharp_control(g, spacing, opened, phi):
    w, _, _, e = g.data
    e = e[:, :9]
    squared = e**2
    # Five columns per appointment test arbitrary colour on the signed span.
    x = np.zeros((len(g.y), 10), complex)
    for j, layout in enumerate((X, Y)):
        idx = np.flatnonzero((w == layout).all(1)).item()
        x[5 * idx : 5 * idx + 5, 5 * j : 5 * j + 5] = np.eye(5)

    def compare(data):
        gram = data.conj().T @ data
        np.testing.assert_allclose(gram[:5, :5], gram[5:, 5:], rtol=0, atol=1e-12)

    observations = []
    for t, layer in enumerate(c.end_watch.s.LAYERS):
        y = x.reshape(-1, 5, 2, 5)
        p = (abs(y @ phi) ** 2).sum(1)
        values = np.column_stack(
            (spacing, opened, e[:, 1] == -2, squared[:, 0] == 9, squared.sum(1))
        )
        observations.append(c.profile.record(p.T @ values))
        if t < 3:
            live = np.nonzero(p.sum(1) > 1e-16)[0]
            assert np.linalg.norm(y[p.sum(1) <= 1e-16]) < 1e-12
            for key in np.unique(squared[live], axis=0):
                compare(y[(squared == key).all(1)].reshape(-1, 10))
        if t < 2:
            for signs in product((-1, 1), repeat=len(layer)):
                v = x
                for k, sign in zip(layer, signs, strict=True):
                    v = (v + sign * (g.gates[k][0] @ v)) / 2
                compare(v)
        if t < 3:
            x = g.layer(layer) @ x
    return observations


def report():
    ref = json.loads((c.profile.HERE / "profile.json").read_bytes())
    links, _, _ = c.guide.registration()
    active = sorted(range(8), key=lambda j: links[j, j + 1])
    sector = c.guide.v5.Sector(
        [(k, k + 1) for k in active], dict.fromkeys(range(9), 1), [0] * 8
    )
    assert (
        tuple(tuple(active[i] for i in row) for row in sector.layers)
        == c.end_watch.s.LAYERS
    )
    assert ref["manifest"] == c.guide.stream.PIN
    assert sha256(c.profile.ARCHIVE.read_bytes()).hexdigest() == ref["guide_sha256"]
    g = c.profile.source.guide(False)
    frame = c.embedding(g)
    w, _, _, cuts = g.data
    spacing, opened = geometry(w)
    f, matched = c.certificate()
    phi = frame.T @ f / np.sqrt(1152)
    result = {
        "manifest": ref["manifest"],
        "homes": c.guide.PATH,
        "unit": UNIT,
        "columns": [
            "maximal",
            "grouped_maximal",
            "tags_on_grouped",
            "mean_square_sum",
            "mean_centred",
        ],
        "control_columns": [
            "spacing",
            "grouped_maximal",
            "first_pair_negative_two",
            "first_square_nine",
            "mean_square_sum",
        ],
        "control": sharp_control(g, spacing, opened, phi),
    }
    for arm, held in (("N", 4), ("P", 5)):
        sel = w[:, 9] == held
        e = cuts[sel, :9]
        phase = ref[arm]["duration_and_phase"][1]
        x, z = c.profile.line(
            g, {"unit": ref["unit"], arm: {"phase": phase}}, arm, held
        )
        u = (e * e).sum(1)
        v = 9 * u - e.sum(1) ** 2
        initial = x
        visits = []
        for layer in c.end_watch.s.LAYERS:
            tensor = x.reshape(-1, 5)
            p = (abs(tensor[sel]) ** 2).sum(1)
            y = tensor[opened]
            triple = np.linalg.norm(y @ frame[matched].T) ** 2
            assert abs(np.linalg.norm(y @ phi) ** 2 - 3 * triple) < 1e-12
            visits.append(
                c.profile.record(
                    [
                        p @ (spacing[sel] == 5),
                        np.linalg.norm(y) ** 2,
                        triple,
                        p @ u,
                        p @ v,
                    ]
                )
            )
            x = g.layer(layer) @ x
        assert np.linalg.norm(x - z * initial) < 1e-10
        result[arm] = {"floors": floors(e, spacing[sel]), "stops": visits}
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
