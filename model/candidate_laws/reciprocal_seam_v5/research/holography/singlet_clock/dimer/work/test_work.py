"""Check every sign using the full short-path sector and the longer blinded comparisons."""

import json

import numpy as np
import pytest
from scipy.linalg import expm

from ... import charge
from .. import ceiling, guides, trees
from . import check, inverse, meters


@pytest.mark.parametrize("mark", [1, 5])
def test_direct_observables(mark):
    h = next(trees.trees()).line()
    n = len(h.homes)
    x, y = guides.placements(n)
    # A generic coherent input, including a nonseparable charge and load pair.
    rng = np.random.default_rng(42)
    a = rng.normal(size=(len(x), 2))+1j*rng.normal(size=(len(x), 2))
    a /= np.linalg.norm(a, axis=0)
    for source in ("deposited", "alternating", "zero"):
        model = h.release(source, mark=mark)
        ss = charge.release.Sector(
            [h.edges[i] for i in h.contacts], {i: (mark if i == 0 else 0 if i == 1 else 4)
                                              for i in range(n)}, model.flux[0, h.contacts])
        pos = np.searchsorted(x*n+y, [v.index(mark)*n+v.index(0) for v in ss.words])
        assert np.array_equal(model.flux[x[pos]][:, h.contacts], ss.fluxes)
        for group, g, active in zip(h.groups, model.gates(h), ss.layers, strict=True):
            np.testing.assert_allclose(g.toarray()[pos][:, pos], expm(-1j*ss._generator(active)),
                                       rtol=0, atol=2e-13)
            for before in a.T:
                readings = []
                for v in (before, g @ before):
                    work = ss.work(v[pos], active)
                    arr = np.zeros((n, n, 1), complex)
                    arr[x, y, 0] = v
                    p = meters.minus(arr, np.array(h.edges)[list(group)].T)[:, 0]
                    np.testing.assert_allclose(1-2*p, work["swap_means"], atol=5e-13, rtol=0)
                    field = (abs(v)**2 @ model.flux[x][:, list(group)]**2)/18
                    readings.append(field+3*np.pi*p)
                np.testing.assert_allclose(*readings, atol=1e-12, rtol=0)


def test_control_gates():
    for tree in trees.trees():
        release = tree.release("alternating", mark=1)
        for group in tree.groups:
            ceiling.check_entries(release, group, release.layer(group))


def test_draws():
    data, held = meters.simulate()
    assert data == json.loads((check.HERE / "meters.json").read_bytes())
    assert held == json.loads((check.HERE / "held.json").read_bytes())


def test_independent_charge_and_dates():
    rows = list(check.evaluate())
    assert len(rows) == 128
    assert {r["pair"][0] for r in rows} == {-3, 1}
    trials = sum(3*(r["size"]-1)+(7 if r["size"] < 90 else 39)+r["size"]+2 for r in rows)
    assert trials == 44416 < inverse.MAX_QUESTIONS
    assert sum(r["size"] for r in rows if r["source"] != "removed") == 7800
    for r in rows:
        options = r["options"]
        if r["source"] == "removed":
            assert not options and r["violations"] > 0
            continue
        assert r["pair"] in options
        unique = (r["source"] == "alternating" or
                  (r["source"] == "deposited" and r["size"] > 90))
        assert (len(options) == 1) == unique
        assert r["violations"] == 0 and r["largest"] < .000361
        assert r["discrepancy"] <= r["budget"] < .021
    assert check.sensitivity(24) == [0]*4
    assert check.sensitivity(48) == [8]*4


def test_withheld_homes_and_reference_fields():
    answers = json.loads((check.HERE / "held.json").read_bytes())
    total = 0
    for (tree, cases), held in zip(check.panels(), answers, strict=True):
        far = tree.foot >= (8 if tree.path.level == 202 else 48)
        for case, key in zip(cases, held, strict=True):
            _, pair, predicted = check.predictions(tree, case)
            for source in ("alternating", "deposited", "zero"):
                bank = case[source]
                assert np.array_equal(tree.release(source).flux[0], bank["reference"])
                # Once the pair is fixed no final occupation is needed to locate it.
                blind = {k: v for k, v in bank.items() if k != "local"}
                p = inverse.locate(tree.parents, blind, *pair)[0]
                assert np.array_equal(p, predicted[source][0])
                y = np.array(key["results"][source]["home"])/inverse.COPIES
                assert max(abs(p[far]-y[far])) < .00027
                total += int(far.sum())
    assert total == 3960


def test_aliases_and_singular_cuts():
    n = inverse.COPIES
    # Zero reference reveals only the ratio of squared charge to duration.
    bank = dict(reference=[0], start=[0], local=[n], before=[round(n/(54*np.pi))], after=[0])
    assert inverse.candidates(bank) == {(q, q*q) for q in range(-18, 19) if q}
    assert inverse.candidates({**bank, "local": [0]}) is None
    with pytest.raises(ValueError, match="zero work contrast"):
        inverse.locate((0,), {**bank, "reference": [1]}, 2, 1)
