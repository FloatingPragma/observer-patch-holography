"""Verify the echoes with the complete registered joint word and electric links."""

import json

import numpy as np
from flint import ctx
from scipy.linalg import expm

from ...consensus.native import law
from . import dates


def test_replay():
    assert dates.run() == json.loads((dates.HERE / "result.json").read_text())


def exact_word(reg, home, word):
    sites = reg["sites"]
    keys = reg["trees"][0]
    edges = [tuple(sites.index(i) for i in reg["order"][k][1:]) for k in keys]
    w = [5] * 15
    w[sites.index(home)] = 4
    fields = tuple(word[k] for k in keys)
    [((post, links, reports), amplitude)] = law.primary(w, edges, fields).items()
    assert (
        post == tuple(w) and links == fields and amplitude == 1 and len(reports) == 14
    )
    sector = law.Sector(edges, dict(enumerate(post)), links)
    index = {sites[state.index(4)]: i for i, state in enumerate(sector.words)}
    u = np.eye(15, dtype=complex)
    for layer in sector.layers:
        u = expm(-1j * sector._generator(layer)) @ u
    return index, u


def test_native_arms():
    reg, words, _, g = dates.setup()
    ab = dates.topology(g)
    sample = [words[i] for i in (161, 149, 368, 359, 346, 340)]
    with ctx.workprec(dates.response.PREC):
        reports = dates.trial(reg, ab, sample)
    for l, word in enumerate(sample):
        for home in g:
            index, u = exact_word(reg, home, word)
            a = index[home]
            for (s, t), (first, back) in ab.items():
                if home != s:
                    continue
                b = index[t]
                trial = np.linalg.matrix_power(u, first)[:, a]
                for n in range(back + 1):
                    read = np.linalg.matrix_power(u, n)[a, :]
                    hit = abs(read[b] * trial[b]) ** 2
                    miss = trial.copy()
                    miss[b] = 0
                    delta = hit + abs(read @ miss) ** 2 - abs(read @ trial) ** 2
                    pred = [0, 0] if n < back else list(map(float, reports[s, t][l]))
                    assert max(abs(delta - pred[0]), abs(hit - pred[1])) < 1e-12


def test_alternating_clocks_and_censorship():
    _, _, _, g = dates.setup()
    ab = dates.topology(g)
    parity = dates.design(g, {p: a + b - 1 for p, (a, b) in ab.items()})["even"]
    u = {i: 5 if i in parity else 6 for i in g}
    # Within each parity allow a different clock gain, with positive lags and
    # symmetric residual delays. The algebraic two-hop reader alone permits both.
    r = {(i, j): u[i] * (a + b - 1) - (u[i] - 4) - 1 for (i, j), (a, b) in ab.items()}
    assert all(d > 0 and d == r[j, i] for (i, j), d in r.items())
    assert 3 * (u[796] - u[1118]) != u[796] - u[1118]
    low, _, high = dates.censor(g)
    assert (
        low["unit_volume_radius_area_ratio"][1]
        < 1
        < high["unit_volume_radius_area_ratio"][0]
    )
