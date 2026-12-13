"""Independent native-order propagation and exact small-kick comparisons."""

from collections import defaultdict
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...runner import check
from . import pair_inertia as m


def mode(n, k):
    t = m.gap.inertia.parameter(n, abs(k) / 2, True)
    if k < 0:
        t = 1 - t
    return np.array(
        [m.gap.inertia.study.amplitude(w, t) for w in combinations(range(n + 4), n)]
    )


def native(words, layer, inverse):
    partner = {x: y for j in layer for x, y in ((j, j + 1), (j + 1, j))}
    result = defaultdict(lambda: 0)
    b = (1 + (-1j if inverse else 1j)) / 2
    for word, amp in words.items():
        factors = [
            ((x, 1 - b), (partner[x], b))
            if x in partner and partner[x] not in word
            else ((x, 1),)
            for x in word
        ]
        for terms in product(*factors):
            target = (terms[0][0], terms[1][0])
            assert target[0] < target[1]
            result[target] += amp * terms[0][1] * terms[1][1]
    return result


def test_native():
    result = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    check(m.read(), result)
    records = [
        r[b] for r in result["trials"] for b in ("direct", "negative_kick") if b in r
    ]
    columns = []
    for r in records:
        a, b = mode(2, r["k"]), mode(1, r["k"] / 2)
        a /= np.linalg.norm(a)
        b /= np.linalg.norm(b)
        for z in (1, 1j):
            columns.append(np.concatenate((a, z * np.kron(b, b))) / np.sqrt(2))
    keys = list(combinations(range(640, 646), 2)) + list(
        product(range(640, 645), range(1400, 1405))
    )
    initial = dict(zip(keys, np.array(columns).T, strict=True))
    doc = json.loads((m.gap.guide.HERE / "guide.json").read_bytes())
    pri = doc["priorities"]
    steps = [[] for _ in range(7)]
    ready = [0] * 2049
    for j in sorted(range(2048), key=pri.__getitem__):
        t = max(ready[j : j + 2])
        steps[t].append(j)
        ready[j] = ready[j + 1] = t + 1
    prefix, parity = m.gap.inertia.align(pri)
    assert len(prefix) == 40 and parity == 0
    state = initial
    for layer in reversed(prefix):
        state = native(state, layer, True)
    for layer in steps + prefix:
        state = native(state, layer, False)
    for key, trial in (("before", initial), ("after", state)):
        # Net action of full exchanges on 1401--1402 down to 644--645.
        def reroute(i):
            return 644 if i == 1402 else i + int(644 <= i < 1402)

        end = {tuple(sorted(map(reroute, word))): v for word, v in trial.items()}
        a, b = end[642, 643], end[642, 644]
        probs = abs(a[:, None] + np.array([1, -1]) * b[:, None]) ** 2 / 2
        np.testing.assert_allclose(
            probs.reshape(-1, 2, 2), [r[key] for r in records], atol=2e-13, rtol=0
        )
        # An unread path record kills the sign contrast.
        incoherent = (abs(a) ** 2 + abs(b) ** 2) / 2
        np.testing.assert_allclose(probs.mean(axis=1), incoherent, atol=2e-13, rtol=0)


def test_exact_curvatures():
    x = sp.Symbol("x", real=True)

    def e(n, k):
        return 2 * sp.atan(sp.Rational(1, n)) + 2 * sp.asin(
            sp.cos(k / 2) / sp.sqrt(n * n + 1)
        )

    compact = e(2, x)
    split = 2 * e(1, x / 2)
    for f in (compact, split):
        assert sp.simplify(f.diff(x, 2).subs(x, 0)) == -sp.Rational(1, 4)
    assert sp.simplify((compact - split).diff(x, 4).subs(x, 0) / 24) == sp.Rational(
        1, 512
    )
    assert sp.simplify(
        (sp.pi - compact - e(3, x)).diff(x, 2).subs(x, 0) / 2
    ) == sp.Rational(5, 24)

    def stationary(n):
        return ((n - sp.I) / (n + sp.I)) ** 2

    assert sp.simplify(-1 / stationary(2) - stationary(3)) == 0
    assert sp.simplify(stationary(2) / stationary(1) ** 2 - 1) != 0


def test_all_angles_and_contrasts():
    for row in m.read()["trials"]:
        for key, n in (("compact", 2), ("one", 1), ("trio", 3), ("low_pair", 2)):
            if key not in row:
                continue
            test = row[key]
            k = row["k"] / (2 if key == "one" else 1)
            t = m.gap.inertia.parameter(n, k / 2, key != "low_pair")
            z, _, lam = m.gap.inertia.study.phases(n, t)
            assert abs(z - complex(*test["cell"])) < 2e-12
            assert abs(lam - complex(*test["sweep"])) < 2e-12
            assert abs(test["order"] - n) < 1e-10
        if "negative_kick" in row:
            assert abs(row["negative_kick"]["gap"] - row["direct"]["gap"]) < 1e-13
