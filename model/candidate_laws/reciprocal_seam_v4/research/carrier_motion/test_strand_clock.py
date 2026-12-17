"""Cross-check the local return clock and its scope."""

import json

import numpy as np
import pytest

from . import strand_clock as sc


def test_replay():
    old = json.loads((sc.HERE / "strand_clock.json").read_bytes())
    result = sc.trial()
    for field in ["word_digest", "panels", "source", "angles"]:
        assert old[field] == result[field]
    bounds = result["proof"]
    assert bounds["minimum_separation"] > 0.0307 and bounds["spectral_rank"] == 80
    assert result["simultaneous_failure_bound"] < 3e-12
    assert result["held"]["max_ordered_error"] < 1e-11
    assert min(result["held"]["wrong_time_misses"]) > 0.0668
    assert result["held"]["joint_excess"][1] > 0.0937
    for pair in bounds["modes"]:
        assert pair["min_signal"] > 0.00068 and pair["separation"] > 0.00047
        assert pair["rounded_to_signal_bound"] < 1e-9


def test_local_recovery():
    result = sc.trial()
    for name, panel in result["panels"].items():
        remap = {
            tag: "new" + str(i) for i, tag in enumerate(reversed(panel["records"]))
        }
        anonymous = {
            "origin": remap[panel["origin"]],
            "records": {remap[k]: v for k, v in panel["records"].items()},
        }
        anonymous["records"]["unknown"] = result["alias_challenge"][name]["sample"]
        reconstructed = sc.decode(anonymous, result["angles"], result["gap"])
        assert sorted(row["return"] for row in reconstructed.values()) == [
            *range(15),
            6943,
        ]
        assert reconstructed["unknown"]["one_line_candidates"] >= 14
        assert result["gains"][name]["residual"] < 2e-7
        anonymous["records"]["unknown"] = [[sc.SHOTS // 2] * 2] * 2
        with pytest.raises(ValueError, match="Silent"):
            sc.decode(anonymous, result["angles"], result["gap"])
    assert result["extra_E3"]["result"]["interval"][0] > result["consensus"][-1][1]


def test_symmetry_resolution():
    _, s, W, x, R, small, _, b, U, index = sc.apparatus()
    sym, sgn, mix = sc.split(W, index)

    # Colour two minus colour three gives an independent copy of the
    # two dimensional representation, invisible to the symmetric average.
    def switched(l):
        image = W.copy()
        image[W == l] = 1
        image[W == 1] = l
        return sc.split(image, index)[2]

    alt = switched(2) - switched(3)
    Q = np.column_stack([sym, sgn, mix, alt])
    assert np.linalg.matrix_rank(Q) == 120
    assert np.max(abs(alt.T @ mix)) == 0
    np.testing.assert_allclose(R @ sym, sym @ U, atol=3e-14, rtol=0)
    np.testing.assert_allclose(sym.T @ x, b, atol=1e-15, rtol=0)
    for proj in (sgn, mix, alt):
        restricted = np.linalg.pinv(proj) @ R @ proj
        np.testing.assert_allclose(R @ proj, proj @ restricted, atol=3e-14, rtol=0)
    shift = np.linalg.pinv(alt) @ R @ alt
    np.testing.assert_allclose(R @ mix, mix @ shift, atol=3e-14, rtol=0)
    for swap, other in zip(s.swaps, small.swaps, strict=True):
        assert np.array_equal(index[swap], other[index])


def test_motion_discriminates_despite_equal_beat():
    _, _, W, x, R, _, _, _, _, _ = sc.apparatus()
    a, b = (W[:, 0] == 2), (W[:, 0] == 3)
    rates = [
        float((a.astype(float) - b) @ abs(np.linalg.matrix_power(R, k) @ x) ** 2)
        for k in range(1, 15)
    ]
    assert max(map(abs, rates)) > 0.1
    assert sc.trial()["difference_gain"] < 1e-8


def test_aperture():
    f = 0.2805397345692564
    q = sc.gate(0)
    assert np.all(q.real >= 0)
    assert abs(q.sum() - 1) < 1e-13
    u = np.arange(sc.N)
    assert abs(q @ np.exp(1j * f * u)) < 1e-11
    assert abs(q @ np.exp(1j * 0.00046 * u)) < 1e-9


def collider_compare():
    """Run from the Collider adapter folder with its free_pair module on the path."""
    import free_pair as native

    source, s, W, x, R, _, _, _, _, _ = sc.apparatus()
    assert native.registration()["guide"] == source["guide"]
    flux = np.stack([native.flux(v) for v in native.POSITIONS])
    word = [native.POSITIONS.index((w.index(4), w.index(5))) for w in W.tolist()]
    full = np.eye(len(W))
    registered = native.visits()["schedule"]
    for layer in registered:
        # Lift every legacy contact including its idle electric phases.
        U = np.diag(np.exp(-1j * s.electric))
        for k in layer:
            gate = native.step([k], flux)
            G = np.zeros_like(U)
            for j, w in enumerate(W.tolist()):
                w[k], w[k + 1] = w[k + 1], w[k]
                l = W.tolist().index(w)
                a, b = word[j], word[l]
                if a == b:
                    # Exchange of two different colours has equal electric price.
                    G[j, j] = gate[a, a] * (1 - 1j) / 2
                    G[l, j] = gate[a, a] * (1 + 1j) / 2
                else:
                    G[j, j] = gate[a, a]
                    G[l, j] = gate[b, a]
            U = G @ np.diag(np.exp(1j * s.electric)) @ U
        full = U @ full
    np.testing.assert_allclose(full, R, atol=2e-14, rtol=0)
    np.testing.assert_allclose(abs(full @ x) ** 2, abs(R @ x) ** 2, atol=2e-14, rtol=0)


def test_held_match_without_origins_or_date_table():
    r = sc.trial()
    bundle = {name: r["panels"][name].copy() for name in ("A_2", "E_3", "joint")}
    del bundle["joint"]["origin"]
    q = sc.joint_prediction(bundle, r["old_counts"])
    for result in q.values():
        assert result["maximum"] < 4.14e-7 and result["nearest_alternative"] > 0.00138
        assert len(set(result["identified_joint_reports"].values())) == 15
    duplicate = next(iter(bundle["joint"]["records"].values()))
    bundle["joint"]["records"] = {**bundle["joint"]["records"], "ambiguous": duplicate}
    with pytest.raises(AssertionError):
        sc.joint_prediction(bundle, r["old_counts"])
