"""Independent full-matching replay, coherent return formula and held comparisons."""

import json
from math import pi

import numpy as np
from scipy.linalg import expm

from . import live_range as m


def test_full_nine():
    # Rebuild all simultaneous generators in priority order, including the
    # spectator contacts omitted in the reduction. Use equal B,C at BC.
    src = json.loads(m.reg.OUT.read_bytes())
    names = {a: s for s, a in m.HOMES.items()}
    ranks = {
        x["rank"]: set([names[r["offset"]], names[x["neighbour"]]])
        for r in src["records"]
        for x in r["slots"]
        if x["rank"] > 0
    }
    edges = [
        next(e for e in m.launch(1, 0) if set(e) == pair)
        for _, pair in sorted(ranks.items())
    ]
    for k, j in ((1, 0), (4, 3)):
        initial = m.launch(k, j)
        probe = 4 if k == 1 else 5
        labels = {
            m.HOMES[x]: probe if x == "D" else 2 if x == "H" else 1 for x in "ABCDEFGHI"
        }
        sector = m.Sector(
            [tuple(m.HOMES[t] for t in edge) for edge in edges],
            labels,
            [initial[e] for e in edges],
        )
        assert tuple(tuple(edges[i] for i in layer) for layer in sector.layers) == (
            ("CB", "GI"),
            ("DC", "BF"),
            ("DE", "BA"),
            ("DG",),
            ("GH",),
        )
        for monitor in (False, True):
            state = sector.launch()
            answers = []
            for n, layer in enumerate((3, 4, 0, 1, 2, 3, 4), 1):
                state = expm(-1j * sector._generator(sector.layers[layer])) @ state
                if n in (1, 2, 6, 7):
                    dst = sector.owners.index(
                        m.HOMES[{1: "G", 2: "H", 6: "D", 7: "H"}[n]]
                    )
                    seen = np.asarray(sector.words)[:, dst] == probe
                    answers.append(np.sum(abs(state[seen]) ** 2))
                    if n == 2 and monitor:
                        state[seen] = 0
            np.testing.assert_allclose(
                answers, m.path(k, j, 2, (1, 1, 1), monitor), rtol=0, atol=2e-14
            )


def analytic(k, j, w):
    fields = m.launch(k, j)

    def coupling(edge):
        x = k * (k + 2 * fields[edge]) / 108
        g = pi / 4
        omega = np.hypot(x / 2, g)
        phase = np.exp(-1j * (g + x / 2))
        q = 1j * np.sin(omega) / omega
        return phase * (np.cos(omega) + x * q / 2), phase * q * g, x

    a, b, x = coupling("DG")
    h, t, _ = coupling("GH")
    i = coupling("GI")[0]
    c, e = [coupling(z)[0] for z in ("DC", "DE")]
    z = (2 - 1j) / 3
    overlap = abs(z) ** 2 * z * (1 + (1j - 1) * w / 2)
    first = a * a * c * e
    second = b * b * h * i * np.exp(-4j * x)
    home = (
        abs(first) ** 2
        + abs(second) ** 2
        + 2 * (first.conjugate() * second * overlap).real
    )
    reaches = abs(a * c * e) ** 2 + abs(b * h * i) ** 2
    return np.array(
        [abs(b) ** 2, abs(b * t) ** 2, home, abs(t) ** 2 * (reaches - home)]
    )


def test_predict_second_visit_without_using_h_hits():
    saved = json.loads(m.OUT.read_bytes())
    for arm, stamp in zip(m.run()["arms"], saved["arms"], strict=True):
        k, j = arm["k"], arm["j"]
        assert stamp["flux"] == arm["flux"]
        for row, old in zip(arm["readings"], stamp["readings"], strict=True):
            np.testing.assert_allclose(
                list(row.values()), list(old.values()), rtol=0, atol=2e-14
            )
            measured = [row[u] for u in ("G1", "H2", "D6", "H7_first")]
            np.testing.assert_allclose(
                measured, analytic(k, j, row["w"]), rtol=0, atol=2e-14
            )
        x, y, z = arm["readings"]
        for row in (y, z):
            shift = row["H7_first"] / row["H2"] - x["H7_first"] / x["H2"]
            assert abs(shift + (row["D6"] - x["D6"]) / x["G1"]) < 2e-14
        assert z["H7_first"] > y["H7_first"] > x["H7_first"]
        assert z["mean_if_seen"] > x["mean_if_seen"] + 0.026
        assert (z["H7_free"] > x["H7_free"]) == (k == 1 and j == 0)
        if j == 0:
            previous = arm
        else:
            for ref, now in zip(previous["readings"], arm["readings"], strict=True):
                assert abs(ref["mean_if_seen"] - now["mean_if_seen"]) < 2e-14
                assert abs(ref["D6"] - now["D6"]) < 2e-14


def test_first_turn_record_and_resolution():
    from itertools import product

    eps = 3e-4
    for arm in m.run()["arms"]:
        k, j = arm["k"], arm["j"]

        def marked(h):
            return np.mean(
                [
                    sum(m.path(k, j, h, t, True, side) for side in (True, False))
                    for t in product((1, 2, 3), repeat=3)
                ],
                axis=0,
            )

        np.testing.assert_allclose(marked(1), marked(2), rtol=0, atol=2e-14)
        R = []
        for row in arm["readings"]:
            s, late = row["H2"], row["H7_first"]
            assert s > 0.245 and late < 0.081
            R.append(late / s)
        assert min(np.diff(R)) > 2 * eps * (1 + 0.081 / 0.245) / (0.245 - eps)
