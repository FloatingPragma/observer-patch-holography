"""Two ordinary charged openings on a nine with independently recoverable groups."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np

from ...check_readings import check
from ..passive_groups import measure as prior
from ..colour_selection.collisions import native

HERE = Path(__file__).parent
p = prior.source
src = p.src
BIRTH = [(44, 48), (40, 56)]
TIPS = [46, 47, 41, 43, 51, 52]
WEAK = [44, 40, 48, 56]
BITS = list(product(range(2), repeat=2))


def identify(g, tips):
    amps = src.colour_arms()[0]
    certain = []
    for i, j in combinations(range(6), 2):
        perm = list(range(6))
        perm[i], perm[j] = perm[j], perm[i]
        r = src.odd(amps, perm)
        assert r in ("1", "1/2")
        if r == "1":
            certain.append([tips[i], tips[j]])
    assert len(certain) == 3
    assert all(
        src.odd(amps, o) == "1" for o in [(2, 3, 0, 1, 4, 5), (0, 1, 4, 5, 2, 3)]
    )
    return certain


def fits(g, pairs, available):
    tips = sum(pairs, [])
    slots = [
        [
            i
            for i in available
            if i not in tips and nx.is_connected(g.subgraph(pair + [i]))
        ]
        for pair in pairs
    ]
    choices = [
        list(z)
        for z in product(*slots)
        if len(set(z)) == 3 and nx.is_connected(g.subgraph(tips + list(z)))
    ]
    return slots, choices


def strict(g, birth, tips, uppers=()):
    initial = [int(i in tips) for i in range(80)]
    for i in uppers:
        initial[i] = 4
    for a, _ in birth:
        initial[a] = 6

    def live(x):
        return {tuple(sorted((a, b))) for a, b in g.edges if {x[a], x[b]} == {0, 6}}

    assert sum(p.readings(initial)) == 0
    assert live(initial) == set(birth)
    found = {}
    for order in permutations(birth):
        for path in product(src.repair_terms(6, 0), repeat=len(order)):
            x = initial.copy()
            for k, ((a, b), w) in enumerate(zip(order, path, strict=True)):
                assert abs(w.amplitude) == F(1, 2) and w.flux == 3 * (w.left == 4)
                x[a], x[b] = w.left, w.right
                assert live(x) == set(order[k + 1 :])
            code = tuple(int(x[a] == 4) for a, _ in birth)
            assert found.setdefault(code, x) == x
    assert len(found) == 2 ** len(birth)
    return np.array(p.readings(initial)), found


def orientation(f, sites, E, P, n, extra=None):
    alpha = 3 * f.write[:, sites].T
    w = f.phase**n
    z = (w - 1) * alpha
    theta = -n * (9 * P.diagonal() + 6 * E) / 108 + (abs(alpha) ** 2) @ w.imag
    if extra is not None:
        theta += 2 * (z @ np.conj(w * extra)).imag
    mixed = -n * P[0, 1] / 6 + 2 * (alpha[0] * alpha[1].conj()).real @ w.imag
    visibility = np.exp(-np.sum(abs(z) ** 2, axis=1) / 2)
    signals = visibility * np.exp(1j * theta) * (1 - np.exp(1j * mixed)) / 2
    return dict(
        count=n,
        means=[float(x) for a in signals for x in (a.real, a.imag)],
        visibility=visibility.tolist(),
        phase=float(mixed),
        score=float(sum(abs(signals))),
    )


def run(mounted=False):
    path = prior.HERE / "result.json"
    prev = json.loads(path.read_bytes())
    t, C, A, D, _, sha = p.old.source.chart(1, mounted)
    assert (
        sha == prev["archive_sha256"]
        and prev["manifest_sha256"] == p.old.source.PINS[0]
    )
    g = nx.Graph(t.seams)
    m = src.Meter(g)
    f = src.loc.Field(C.toarray(), A, t.seams, 1)
    pairs = identify(g, TIPS)
    slots, answers = fits(g, pairs, range(80))
    assert answers == [WEAK[:3]]
    assert all(set(g[i]) <= set(WEAK + TIPS) for i in WEAK)
    assert all(sorted(e) in pairs for e in g.subgraph(TIPS).edges)
    q, stocks = strict(g, BIRTH, TIPS)
    rows = []
    for a, b in BITS:
        x = stocks[a, b]
        price, options = prior.endings(g, m, x)
        delta, word = min((e for e in options if e[0]), key=lambda h: abs(h[0]))
        after = p.exchange(x, word)
        rows.append(
            dict(
                bits=[a, b],
                cuts=[2 + src.Q[x[i]] for i in WEAK[:3]],
                price=str(F(price, 18 * m.den)),
                options=len(options),
                change=str(F(delta, 18 * m.den)),
                edges=[list(e) for e in word],
                parts=prior.components(g, after),
            )
        )
    assert (
        rows[1]["parts"] == [1, 1, 8]
        and min(range(4), key=lambda i: abs(F(rows[i]["change"]))) == 1
    )
    for tips, birth in [(TIPS, BIRTH), (list(src.TIPS), list(src.BIRTH))]:
        strict(g, birth + [(10, 13)], tips + [0, 11, 36])
    old = identify(g, list(src.TIPS))
    aliases = []
    for extra in [[], [10, 13]]:
        aliases.append(fits(g, old, [32, 17, 70, 19] + extra)[1])
    assert [len(v) for v in aliases] == [1, 6]

    sites = [t.seams.index(e) for e in BIRTH]
    R = D.toarray().astype(int)[:, sites]
    H = R.T @ m.exact @ R
    E = R.T @ m.exact @ q
    P = np.asarray(H / m.den, float)
    e = np.asarray(E / m.den, float)
    pulse = 3 * f.write[:, sites[0]]
    assert 0.02394 < P[0, 1] / 6 < 0.02395 and P[0, 0] > 0.665 and P[1, 1] > 0.738
    signals = [orientation(f, sites, e, P, n) for n in (0, 1, 131, 262, 394)]
    shifted = orientation(f, sites, e, P, 131, 4 * pulse)
    assert abs(signals[2]["score"] - shifted["score"]) < 1e-12
    assert max(abs(np.subtract(signals[2]["means"], shifted["means"]))) > 0.02
    assert min(signals[i]["score"] for i in (2, 4)) > 1.7
    assert signals[1]["score"] < 1e-10
    # Same internal opening and tags on it, but move the second double to a bridge.
    off = [BIRTH[0], (17, 19)]
    offsites = [t.seams.index(k) for k in off]
    _, split = strict(g, off, [46, 47, 14, 29, 51, 52], (40,))
    assert np.linalg.norm(f.write[:, offsites[1]]) < 1e-12
    r = D.toarray().astype(int)[:, offsites]
    assert (r.T @ m.exact @ r)[0, 1] == 0
    broken = prior.components(g, split[0, 0])
    assert broken == [4, 7]
    return dict(
        **{
            k: prev[k] for k in ("archive_sha256", "manifest_sha256", "release", "seed")
        },
        prior_sha256=p.old.source.digest(path),
        birth=[list(k) for k in BIRTH],
        pairs=pairs,
        coverage=native.run(),
        candidate_slots=slots,
        answers=answers,
        aliases=aliases,
        source=dict(
            selector="2/135", orders=2, collars=4, words=4, per_word="1/270", settings=4
        ),
        rows=rows,
        electric=[str(F(int(x), m.den)) for x in E],
        projector=[[str(F(int(x), m.den)) for x in row] for row in H],
        signals=signals,
        shifted=shifted,
        split=dict(edge=[17, 19], components=broken, score=0),
        bound=dict(window=263, minimum=1.70, marked=0, per_mean_error=0.02),
    )


if __name__ == "__main__":
    file = HERE / "result.json"
    r = run("--mounted" in sys.argv)
    if "--write" in sys.argv:
        file.write_text(json.dumps(r, indent=2) + "\n")
    check(r, json.loads(file.read_bytes()), {}, floats=1e-9)
    print(r["signals"], r["shifted"])
