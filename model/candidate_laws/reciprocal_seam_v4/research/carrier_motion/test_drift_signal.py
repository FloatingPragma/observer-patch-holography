"""Independent operator and held-data checks for the endpoint comparison."""

import json
from copy import deepcopy

import numpy as np
import pytest
from flint import ctx
from scipy.linalg import expm

from . import drift_signal as d


def test_replay():
    expected = json.loads((d.HERE / "drift_signal.json").read_bytes())
    result = json.loads(json.dumps(d.report()))
    assert result["source"] == expected["source"]
    assert result["suffix_offers"] == [7, 5, 3, 1]
    for p, q in zip(result["panels"], expected["panels"], strict=True):
        assert p["tags"] == q["tags"]
        assert p["nearest_wrong_tag_gap"] > 0.00048
        assert p["odd_BC"] > 0.99999
        assert p["least_difference_singular"] > 0.172
        np.testing.assert_allclose(p["ordered"], q["ordered"], atol=2e-10, rtol=0)
    meter = result["middle_electric"]
    assert meter["each_error"] < 0.03
    assert all(v["net_A_B_to_C_D_E"] < -0.88 for v in meter["readings"])
    for pair in result["check"]["cycle_four_internal_pair"]:
        assert min(pair["held"][0], pair["DB_BD"][0]) > 0.156
        assert max(pair["held"][1], pair["DB_BD"][1]) < 0.074


def independent(free=False):
    src, trial, _ = d.panels()
    sector, words, *_ = d.born.release(src)
    perm = [
        next(t for t, w in enumerate(words) if w[i] == 4 and w[j] == 5)
        for i, j in d.ORD
    ]
    V = np.eye(20)
    for layer in sector.layers:
        H = sector._generator(layer)
        if free:
            H -= np.diag(sector.electric)
        V = expm(-1j * H) @ V
    return V[np.ix_(perm, perm)], trial


def test_rule_and_price():
    U, trial = independent()
    with ctx.workprec(192):
        exact = d.transfer(trial["schedule"])
        np.testing.assert_allclose(
            U,
            np.array([[complex(z) for z in row] for row in exact.tolist()]),
            atol=1e-14,
            rtol=0,
        )
    # At zero electric price exchanging the two labels commutes with
    # every cycle. All local colour questions ignore that change.
    no_price, _ = independent(True)
    flip = [d.ORD.index((j, i)) for i, j in d.ORD]
    np.testing.assert_allclose(no_price, no_price[np.ix_(flip, flip)], atol=1e-14)
    assert np.max(abs(U - U[np.ix_(flip, flip)])) > 0.01


def test_nontrivial_completeness():
    U, _ = independent()
    rng = np.random.default_rng(149)
    for site in (0, 4):
        keep = np.array([k for k, r in enumerate(d.ORD) if site not in r])
        P = np.diag([int(site not in r) for r in d.ORD])
        timed = []
        H = P
        for _ in range(144):
            timed.append(H[np.ix_(keep, keep)])
            H = U.conj().T @ H @ U
        # Complex matrix basis instead of the real Hermitian coordinates.
        A = np.array(timed).reshape(144, 144)
        assert np.linalg.svd(A, compute_uv=False)[-1] > 0.0014
        # Predict a signed interior contrast on a different coherent mixture.
        V = np.linalg.matrix_power(U, 4)[:, keep]
        hidden = np.diag([int(r == (3, 1)) - int(r == (1, 3)) for r in d.ORD])
        weights = np.linalg.solve(A.T, (V.conj().T @ hidden @ V).ravel())
        initial = rng.standard_normal((12, 4)) + 1j * rng.standard_normal((12, 4))
        initial /= np.linalg.norm(initial)
        trial = np.sum(np.abs(V @ initial) ** 2 * np.diag(hidden)[:, None])
        score = np.array([np.vdot(initial, M @ initial) for M in timed])
        assert abs(trial - weights @ score) < 1e-11


def test_release_and_tag_controls():
    _, _, local = d.panels()
    rec = local["panels"][0]["records"]
    ref = local["reference_tag"]
    p, t, _ = d.tag(rec, ref)
    assert [k for k, _ in t] == [0, 1, 2, 4, 5, 7, 9, 10]
    q = deepcopy(rec)
    start = next(row["colour"] for row in q if row["tag"] == ref)
    start[1] = start[2]
    with pytest.raises(ValueError):
        d.tag(q, ref)
    assert p[0] == 1
