"""Exact primal and separating integer certificates for first-reply lotteries."""

from itertools import permutations
import json
from pathlib import Path

import numpy as np

from . import first_replies as f

DATA = json.loads(Path(__file__).with_name("long_lottery.json").read_bytes())
PROFILES = DATA["profiles"]
WEIGHTS = ([0, 3, 4, 3, 0], [5, 8, 9, 8, 5])
SITE_NORM = (2, 3, 3, 3, 2)


def bank(inventory):
    """Columns are scaled by 4**(age+1) for replies and by 2 for local scores."""
    words = sorted(set(permutations(inventory)))
    swaps = [
        np.array([words.index(w[:j] + (w[j + 1], w[j]) + w[j + 2 :]) for w in words])
        for j in range(4)
    ]
    eye = np.eye(len(words), dtype=object)
    p = [np.stack([eye - eye[ix], 0 * eye]) for ix in swaps]

    def pull(op, j):
        # Twice T† op T for T = (I + i swap) / sqrt(2) up to common phase.
        ix = swaps[j]
        r, i = op
        return np.stack(
            [r + r[ix][:, ix] - i[:, ix] + i[ix], i + i[ix][:, ix] + r[:, ix] - r[ix]]
        )

    scores = [
        2 * p[0],
        p[0] + pull(p[1], 0),
        p[2] + pull(p[1], 2),
        p[2] + pull(p[3], 2),
        2 * p[3],
    ]
    history = []
    for age in range(75):
        triple = []
        for j in range(3):
            if age < 2:
                sender_link = j + (j + age) % 2
                receiving = 2 * j + 1 - sender_link
                remote = 2 * receiving - sender_link
                v = pull(p[receiving], remote) if 0 <= remote < 4 else 2 * p[receiving]
                if age:
                    v = pull(pull(v, 2), 0)
            else:
                v = history[-2][j]
                for k in (3, 1, 2, 0):
                    v = pull(v, k)
            triple.append(v)
        history.append(triple)
    return np.array(history).reshape(225, -1).T, np.array(scores).reshape(5, -1).T


def test_all_initial_colours_and_exact_first_start():
    assert DATA["chart"] == f.st.src.shared_relays.preparation(4)
    assert [x["w"] for x in PROFILES] == list(WEIGHTS)
    assert [x["last_start"] for x in PROFILES] == [74, 39]
    # Every colour count up to common permutation. Include all coherences.
    for inventory in ("11111", "11112", "11122", "11123", "11223"):
        replies, local = bank(inventory)
        for row in PROFILES:
            n = row["last_start"]
            den = row["denominator"]
            settings = row["settings"]
            assert max(t for t, _, _ in settings) == n
            assert all(a > 0 and 0 <= t <= n and j in range(3) for t, j, a in settings)
            assert len(settings) == len({(t, j) for t, j, _ in settings}) == 30
            assert den > 0 and sum(a for _, _, a in settings) == den * sum(
                w * s for w, s in zip(row["w"], SITE_NORM, strict=True)
            )
            lhs = sum(
                (a * 4 ** (n - t)) * replies[:, 3 * t + j] for t, j, a in settings
            )
            rhs = local @ row["w"]
            assert np.array_equal(2 * lhs, den * 4 ** (n + 1) * rhs)
            if inventory == "11122":
                ix, weight = zip(*row["separator_entries"], strict=True)
                assert min(weight @ replies[list(ix), : 3 * n]) > 0
                assert weight @ rhs[list(ix)] < 0


def test_independent_arrivals_and_control():
    _, layers = f.st.src.inputs()
    arrivals = f.st.arrivals()
    travel = json.loads(f.st.OUT.read_bytes())["cases"]
    pooled = {}
    for name, rho in arrivals.items():
        table = f.probes(rho, layers, ages=79)
        scores = np.array(travel[name]["local"]) / f.st.UNIT
        for k, row in enumerate(PROFILES):
            size = sum(w * s for w, s in zip(row["w"], SITE_NORM, strict=True))
            # For a B origin reflect the selected paths.
            rates = np.array(
                [
                    sum(
                        (a / row["denominator"])
                        * table[r + t, j if r % 2 == 0 else 2 - j]
                        for t, j, a in row["settings"]
                    )
                    / size
                    for r in range(5)
                ]
            )
            assert max(abs(rates[:, 0] - 1 / 3)) < 1e-12
            contrast = 1.5 * (rates[:, 1] - rates[:, 0])
            assert (
                max(abs((8 * contrast - 1) * size / 3 - scores[:5] @ row["w"])) < 1e-11
            )
            pooled[name, k] = contrast
    for k, size in enumerate((30, 95)):
        a, b, c = (pooled[name, k] for name in ("minus", "plus", "marked"))
        np.testing.assert_allclose(2 * c, a + b, atol=1e-13, rtol=0)
        np.testing.assert_allclose(
            a - b, 0.3 * np.array(WEIGHTS[k]) / size, atol=1e-13, rtol=0
        )
