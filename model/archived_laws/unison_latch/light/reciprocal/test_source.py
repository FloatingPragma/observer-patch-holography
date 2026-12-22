"""Observer receipts and controls for the reference and angular response tests."""

import json
from math import log

import numpy as np
import pytest

from . import opening_label as label, sky_flux as sky, sky_source as source


def compare(new, saved):
    if isinstance(new, dict):
        assert new.keys() == saved.keys()
        for k, v in new.items():
            compare(v, saved[k])
    elif isinstance(new, list):
        assert len(new) == len(saved)
        for a, b in zip(new, saved, strict=True):
            compare(a, b)
    elif isinstance(new, float):
        assert new == pytest.approx(saved, rel=1e-8, abs=1e-9)
    else:
        assert new == saved


def test_opening_detector():
    data = label.report()
    compare(data, json.loads(label.OUT.read_text()))
    for k in ["local", "ring"]:
        assert data[k]["first"] == 14 and data[k]["later"] == 246
        assert data[k]["largest_first"] < 2e-13
        assert data[k]["smallest_later"] > 3e-5
    assert all(v["offer_pairs"] == 11 for v in data["cases"].values())
    # Supply just the eleven required pairs. Damaging a close breaks the test.
    for level, seed, info, t in sky.inputs():
        if seed not in (202612919, 202612911):
            continue
        mesh = sky.current.layout(info)
        row = data["cases"][str(seed)]
        e = row["seam"]
        used, _ = label.ring_edges(mesh, e)
        partial = []
        for name in ("lo", "hi"):
            x = np.full_like(t[name][:2], np.nan)
            x[:, used] = t[name][:2, used]
            partial.append(x)
        c = t["close"][:2, e].copy()
        np.testing.assert_allclose(
            label.ring(*partial, c, mesh, e), row["ring"][:2], atol=1e-12
        )
        c[0] += 10
        assert label.ring(*partial, c, mesh, e)[0] > 1


def test_separation():
    data = source.report()
    compare(data, json.loads(source.OUT.read_text()))
    assert data["matched_error"] < 1e-11
    assert data["intercept_miss"] > 1
    assert data["hands"]["first_word_agreements"] == [8, 8, 0, 0, 0]
    assert data["hands"]["unmatched_total"] == 6
    for k, row in data["sources"].items():
        v = np.array(row["direction"])
        assert abs(v.sum()) < 1e-14 and v[2:].sum() == pytest.approx(1)
        assert max(row["slopes"].values()) < -0.6
        assert row["maximum_binary_slope"] < -0.024
        for cut in ["4", "6"]:
            assert row["slopes"][cut + "_panel"] == pytest.approx(-log(3))
            assert row["slopes"][cut + "_calibrated"] <= row["maximum_binary_slope"]
        for entry in row["angular"].values():
            a, b = entry["matrix"][0]
            e, d = entry["matrix"][1]
            assert abs(b - e) < 1e-12
            # Positive definiteness after reducing both diagonal entries.
            assert a > 0.001 and (a - 0.001) * (d - 0.001) > b * b
        for spec in row["bands"].values():
            assert spec["prefix_minimum"] > 0.018
            if k == "common":
                assert min(spec["changes"]) > 0.0034
    fit = data["raw_fit"]
    assert min(fit["weights"]) > 0 and fit["maximum_error"] < 1e-10
    assert data["slopes"]["4_recorded"][2] != data["slopes"]["4_recorded"][3]


def test_ordinary_bounds():
    _, seed, info, t = next(sky.inputs())
    assert seed == 202612919
    m = source.mean_fields(info, t)
    W = sky.sky.instrument(info)[0]
    for G in source.grams(m @ W).values():
        a, b = G[12], G[35]
        for block in [a, b - 0.2316 * a, 0.6824 * a - b]:
            assert block[0, 0] > 0 and np.linalg.det(block) > 0
    alt = source.natural()["pairs"]
    assert alt["5_to_6"]["bounds"]["quadrupole"][1] > 1
    for extremes in alt["13_to_36"]["extremes"].values():
        assert extremes[0][1] < 0 < extremes[1][1]


def test_all_proper_turns_on_measured_columns():
    # Rotate an ordered adjacent pair through all 60 choices.
    _, _, info, _ = next(sky.inputs())
    W, _, _, u, _ = sky.sky.instrument(info)
    mesh = sky.current.layout(info)
    x = sky.sky.surface.chart(info["faces"]).xyz
    homes = sky.sky.unit(x[np.asarray(info["faces"])].sum(axis=1))

    def frame(a, b):
        return np.vstack((a, b, np.cross(a, b)))

    pairs = np.argwhere(np.isclose(u @ u.T, 1 / np.sqrt(5)))
    assert len(pairs) == 60
    initial = frame(*u[pairs[0]])
    address = np.full((mesh.n, mesh.n), -1)
    address[tuple(mesh.pair.T)] = np.arange(len(mesh.pair))
    characters = []
    for pair in pairs:
        q = np.linalg.solve(initial, frame(*u[pair]))
        perm = np.argmax((homes @ q) @ homes.T, axis=1)
        np.testing.assert_allclose(homes[perm], homes @ q, atol=1e-9)
        a, b = perm[mesh.pair].T
        which = address[np.minimum(a, b), np.maximum(a, b)]
        np.testing.assert_array_equal(np.sort(which), np.arange(len(which)))
        image = W[which] * np.sign(b - a)[:, None]
        R = W.T @ image
        np.testing.assert_allclose(image, W @ R, atol=1e-10)
        p, r = R[:3, :3], R[3:8, 3:8]
        expected = np.zeros_like(R)
        for j in (0, 8):
            expected[j : j + 3, j : j + 3] = p
            expected[j + 3 : j + 8, j + 3 : j + 8] = r
        np.testing.assert_allclose(R, expected, atol=1e-10)
        characters.append([np.trace(p), np.trace(r)])
    chi = np.array(characters)
    np.testing.assert_allclose(chi.T @ chi / 60, np.eye(2), atol=1e-10)


def test_pair_reader():
    from . import native, pair_price as pair

    data = pair.report()
    compare(data, json.loads(pair.OUT.read_text()))
    assert (
        data["contacts"],
        data["mutual"],
        data["strict"],
        data["mutual_strict"],
    ) == (2400, 265, 73, 14)
    assert data["maximum_error"] < 3e-13
    assert min(data["advantage"].values()) > 3.8
    assert data["mutual_advantage"]["positive_quarter"] < -1
    assert data["mutual_advantage"]["random_sign"] < 0
    assert data["sign_information"]["maximum"] < 0.12
    codes = set()
    for case in data["cases"].values():
        codes.update(row["word"] for row in case["mutual"])
        for row in case["strict"]:
            p = row["probabilities"]
            np.testing.assert_allclose(
                np.mean([p["positive_quarter"], p["negative_quarter"]], axis=0),
                p["random_sign"],
                atol=1e-13,
            )
            for k in ["independent", "dephase_left", "dephase_right"]:
                for axis in (0, 1):
                    np.testing.assert_allclose(
                        np.array(p[k]).reshape(2, 2).sum(axis=axis),
                        np.array(p["pi"]).reshape(2, 2).sum(axis=axis),
                        atol=1e-13,
                    )
    assert codes == {0, 10, 12, 22, 28, 30, 40, 50, 52, 58, 68, 70, 80}

    # Every orientation represented on one sphere. Average the two legal
    # odd alternatives equally, irrespective of how often they occurred.
    rows = data["cases"]["202612922"]["mutual"]
    w = {r["word"]: r["ray_loss"] / 12 for r in rows}
    assert (w[0] + w[40] - (w[10] + w[12] + w[28] + w[30]) / 2) / 2 == pytest.approx(
        -1 / 24
    )
    assert (w[22] + w[58]) / 2 == pytest.approx(1 / 12)

    # Independent rotation and tag implementation on all 12 L1 openings.
    checks = 0
    for archive in (sky.held.load(), sky.fresh.load()):
        for arm, (info, t, h) in archive:
            recorded = {
                tuple(r["sites"]): r for r in data["cases"][str(arm[0])]["strict"]
            }
            old = {
                tuple(g["sites"]): g
                for g in native.opening(info, t, h)
                if len(g["sites"]) == 2
            }
            assert old.keys() == recorded.keys()
            for address, g in old.items():
                row = recorded[address]
                assert g["signs"] == row["signs"]
                np.testing.assert_allclose(
                    g["probabilities"]["full"], row["probabilities"]["pi"], atol=1e-13
                )
                checks += 1
    assert checks == 42


def test_fair_price_and_conditional_hand():
    for a in range(3):
        for b in range(3):
            f = np.array([(a + b) // 2 - a, (a + b + 1) // 2 - a])
            assert f.mean() == (b - a) / 2 and (f**2).mean() == abs(a - b) / 2
    for p, q in [(0.5, 0.5), (0.3, 0.5), (0.5, 0.6), (0, 1)]:
        for angle in [0, np.pi / 2, np.pi]:
            wave = np.outer(np.sqrt([1 - p, p]), np.sqrt([1 - q, q])).astype(complex)
            wave[1, 1] *= np.exp(1j * angle)
            det = np.linalg.det(wave @ wave.conj().T)
            assert det == pytest.approx(
                4 * p * (1 - p) * q * (1 - q) * np.sin(angle / 2) ** 2
            )
            assert bool(np.isclose(det, 0.25)) == (p == q == 0.5 and angle == np.pi)
