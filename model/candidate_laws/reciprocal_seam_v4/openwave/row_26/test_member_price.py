"""Direct checks against the complete registered sectors, including coherent paths."""

from itertools import product
import json

import numpy as np
import pytest
from scipy.linalg import expm

from . import member_price as q
from ...dynamics import RATE, Sector, WORK_PER_PHASE

DATA = json.loads(q.OUT.read_bytes())
EXAMPLES = json.loads(q.m.OUT.read_bytes())["inputs"]["examples"]


def test_receipt_and_examples():
    assert DATA == q.report()
    for f in ("0", "-1"):

        def excess(group):
            visits = DATA["groups"][str(group)]["fields"][f]["visits"]
            return np.array([v["excess_by_single_removal"] for v in visits]) / q.SCALE

        unlike, late, early = map(excess, q.m.SAMPLES)
        np.testing.assert_array_equal(early, [[1, 1, 0], [0, 0, 0]])
        assert not unlike[:2].any() and not unlike[:, 2].any()
        assert min(unlike[2, :2]) > 0.24999
        assert not late[0].any() and not late[1, 0]
        assert min(late[1, 1:]) > 0.5 and min(late[2]) > 0.062
        assert (
            q.next_charge(int(f))["vacancy_4"] - q.next_charge(int(f))["intact"] > 0.027
        )


def altered(s, removed):
    return Sector(
        s.edges,
        {i: (0 if i in removed else w) for i, w in enumerate(s.initial)},
        s.fluxes[0],
    )


def charge_law(s, v):
    codes = (np.array(s.words) == 5) @ (1 << np.arange(6))
    return np.bincount(codes, weights=abs(v) ** 2, minlength=64)


@pytest.mark.parametrize("x", EXAMPLES)
@pytest.mark.parametrize("f", [0, -1])
def test_every_substitution_and_live_price(x, f):
    s = q.m.guide(x, f)
    neutral, weights = q.weights(s)
    assert (np.stack(list(weights.values())) > 0).sum(axis=0).max() <= 1
    before = [s.evolve(i) for i in range(len(s.layers) + 1)]
    for bits in product((0, 1), repeat=3):
        mask = np.array(bits)
        inv = altered(s, neutral[mask.astype(bool)])
        assert inv.exterior == s.exterior
        v = inv.launch()
        for i, layer in enumerate(inv.layers):
            ref = s.work(before[i], layer)
            got = inv.work(v, layer)
            assert abs(got["field"] - ref["field"]) < 1e-12
            odds = (np.array(ref["swap_means"]) - got["swap_means"]) / 2
            cut = np.array([mask @ weights[k] @ (1 - mask) for k in layer])
            np.testing.assert_allclose(2 * odds, cut, atol=1e-13, rtol=0)
            d = (got["total"] - ref["total"]) / WORK_PER_PHASE
            assert abs(d - RATE * sum(cut)) < 1e-13
            v = expm(-1j * inv._generator(layer)) @ v
            np.testing.assert_allclose(
                charge_law(inv, v), charge_law(s, before[i + 1]), atol=1e-13, rtol=0
            )


@pytest.mark.parametrize("f", [0, -1])
def test_charge_reader_on_second_sweep(f):
    s = q.m.guide(next(x for x in EXAMPLES if x["group"] == 4078072624), f)
    answers = q.next_charge(f)
    for key, guide in [("intact", s), ("vacancy_4", altered(s, [4]))]:
        # Keep the first readout in separate orthogonal branches with no feedback.
        lower = np.array(guide.words)[:, 3] == 5
        v = guide.evolve(1)
        columns = np.column_stack([v, v * lower, v * (~lower)])
        for layer in guide.layers[1:] + guide.layers[:1]:
            columns = expm(-1j * guide._generator(layer)) @ columns
        p, yes, no = (abs(columns[lower]) ** 2).sum(axis=0)
        assert abs(p - answers[key]) < 1e-12
        assert abs(yes + no - answers["copied_3_either"]) < 1e-12


@pytest.mark.parametrize("f", [0, -1, -2])
def test_full_neutral_response(f):
    s = q.m.guide(next(x for x in EXAMPLES if x["group"] == 4078072624), f)
    ref = s.work(s.evolve(1), s.layers[1])["total"] / WORK_PER_PHASE
    y = q.next_charge(f)
    bridge = s.edges.index((4, 5))
    for removed in ([], [4], [4, 5], [1, 4, 5]):
        g = altered(s, removed)
        keep = np.all((np.array(g.words) == 5) == (np.array(s.initial) == 5), axis=1)
        v = np.eye(len(g.words))[:, keep]
        assert v.shape[1] == (3 if len(removed) in (1, 2) else 1)
        eye = np.eye(v.shape[1])
        odd = (eye - v.T @ v[g.swaps[bridge]]) / 2
        a, b, c = [g._generator(layer) for layer in g.layers]
        first = expm(-1j * a) @ v
        mask = (np.array(g.words) == 5) @ (1 << np.arange(6))
        after = first
        for i, h in enumerate([None, b, c], 1):
            if h is not None:
                after = expm(-1j * h) @ after
            nominal = charge_law(s, s.evolve(i))
            for code in set(mask):
                u = after[mask == code]
                np.testing.assert_allclose(
                    u.conj().T @ u, nominal[code] * eye, atol=1e-12, rtol=0
                )
        work = first.conj().T @ b @ first - ref * eye
        np.testing.assert_allclose(work, y["price_per_odd"] * odd, atol=1e-12, rtol=0)
        final = expm(-1j * a) @ expm(-1j * c) @ expm(-1j * b) @ first
        yes = final[np.array(g.words)[:, 3] == 5]
        delta = yes.conj().T @ yes - y["intact"] * eye
        np.testing.assert_allclose(delta, y["change_per_odd"] * odd, atol=1e-12, rtol=0)
        np.testing.assert_allclose(
            delta, y["change_per_price"] * work, atol=1e-12, rtol=0
        )


def test_same_price_opposite_sign():
    a, b = q.next_charge(-1), q.next_charge(-2)
    assert a["price_per_odd"] == b["price_per_odd"]
    assert a["change_per_odd"] > 0.054 and b["change_per_odd"] < -0.032
