"""Verify the one-pair comparison against the full pointer and independent currents."""

from itertools import combinations
import json

import numpy as np
import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.row_14.isolated_response import (
    study as s,
)


def test_replay():
    assert s.run() == json.loads((s.HERE / "result.json").read_text())


def test_six_and_replacements():
    t, c, a, div, _, _ = s.mass.tags.loc.src.chart(1)
    g = nx.Graph(t.seams)
    data = json.loads((s.HERE / "result.json").read_text())
    D = div.toarray()
    # Independent minimum-norm response to balanced inputs.
    G = np.linalg.pinv(D)
    assert np.max(abs(D @ G - (np.eye(80) - 1 / 80))) < 1.0e-10
    edge = t.seams.index((44, 48))

    def prices(tips):
        q = np.zeros(80)
        q[tips] = 1
        pair = []
        for k in [51, 50]:
            val = []
            for j in [48, 44]:
                x = q.copy()
                x[[k, j]] = -3
                e = G @ x
                val.append(e @ e / 18)
            pair.append(val[0] - val[1])
        return np.mean(pair)

    def members(row):
        return [v for group in row["groups"] for v in group[1:]]

    main = next(x for x in data["layouts"] if x["relative"] == 0)
    for row in data["layouts"]:
        tips = members(row)
        assert abs(prices(tips) - row["mean"]) < 1.0e-9
        q = np.zeros(80)
        q[tips] = 1
        q[[51, 48]] = -3
        assert abs(row["drop"] + (G @ q)[edge]) < 1.0e-9
        for index, n in enumerate(data["waits"]):
            z = complex(*row["signs"][index])
            blank = complex(*main["signs"][index])
            assert abs(z / blank - np.exp(1j * n * row["relative"] / 6)) < 2.0e-9
        signed = complex(*row["offset_signs"]) / complex(*main["offset_signs"])
        assert abs(6 * np.angle(signed) / 120 - row["relative"]) < 1.0e-9
    for r in data["replacements"]:
        tips = [r["first"], 49, 52, 56, 53, 55]
        vac = set(range(80)) - set(tips) - {51, 50, 48, 44}
        x = prices(tips)
        changes = []
        for i in vac:
            trial = tips.copy()
            trial[trial.index(r["site"])] = i
            changes.append(x - prices(trial))
        np.testing.assert_allclose(
            [min(changes), max(changes)], [r["least"], r["most"]], atol=1.0e-9
        )
    assert all(
        min(nx.shortest_path_length(g, v, i) for v in (48, 44)) > 2 for i in (53, 73)
    )
    assert (
        min(abs(x["mean"] - y["mean"]) for x, y in combinations(data["layouts"], 2))
        > 0.00249
    )


def test_receiver_as_marginal_of_two_pointers():
    t, c, a, div, _, _ = s.mass.tags.loc.src.chart(1)
    f = s.mass.tags.loc.Field(c.toarray(), a, t.seams, 1)
    D = div.toarray().astype(int).astype(object)
    g = nx.Graph(t.seams)
    m = s.mass.tags.Meter(g)
    rows = json.loads((s.HERE / "result.json").read_text())["layouts"]
    for p in (s.MAIN, ((49, 69), (52, 56), (53, 55))):
        r = next(
            row for row in rows if [tuple(t[1:]) for t in row["groups"]] == list(p)
        )
        _, _, _, reports = s.mass.records(sum(p, ()), t.seams, g, D, m)
        alpha = np.array([f.write @ reports[k][1] for k in s.mass.KEYS])
        for n, observed in zip(s.WAITS, r["signs"], strict=True):
            d = (f.phase**n - 1) * alpha
            w = np.array(
                [
                    float(reports[k][0] @ m.exact @ reports[k][0]) / (m.den * 18)
                    for k in s.mass.KEYS
                ]
            )
            phase = -n * w / 6 + (abs(alpha) ** 2) @ (f.phase**n).imag
            v = np.exp(1j * phase - np.sum(abs(d) ** 2, axis=1) / 2)
            rho = np.outer(v, v.conj()) * np.exp(d @ d.conj().T) / 4
            marginal = np.trace(rho.reshape(2, 2, 2, 2), axis1=0, axis2=2)
            assert abs(2 * marginal[1, 0] - complex(*observed)) < 1e-9
