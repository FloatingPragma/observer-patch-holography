"""Reproduce the two record-only scores, then unblind independent input checks."""

import json
from math import comb, log

import numpy as np
import pytest

from ...chime import sphere
from ...unison_loom import connection
from ..echo.test_echo import compare
from . import heat, random_runs, validation_runs


@pytest.mark.parametrize(
    "panel,name,writes,empty,second,positive",
    [
        (random_runs, "heat", 390, 17, 67, 64),
        (validation_runs, "validation", 341, 7, 60, 56),
    ],
)
def test_panels(panel, name, writes, empty, second, positive):
    r = heat.report(panel)
    compare(r, json.loads((panel.HERE / (name + ".json")).read_bytes()))
    assert (r["total"], r["seals"], r["writes"], r["empty"]) == (
        96,
        1920,
        writes,
        empty,
    )
    assert r["moments"]["one"]["n"] == 96 - empty
    assert r["moments"]["next_pentagon"]["n"] == second
    assert r["determinant_error"] < 1e-12
    assert r["signed"]["full"]["positive"] == positive
    for k, row in r["signed"].items():
        n = 0 if k == "zero" else second
        assert row["used"] == n
        wins = sum(x > 0 for x in row["scores"])
        assert row["positive"] == wins
        exact = sum(comb(n, j) for j in range(wins, n + 1)) / 2**n
        assert row["tail"] == pytest.approx(exact, rel=1e-12, abs=0)
    assert r["signed"]["full"]["tail"] < 0.01
    for k in ("opening_vs_identity", "next_vs_fresh", "next_vs_no_gain"):
        assert r["likelihood"][k]["sum"] > log(100)


def orientation(i):
    """Use the native oriented cycles, with an integer sign flood for global sewing."""
    mesh = connection.Mesh(i)
    c = np.zeros((30, 12), dtype=int)
    for vertices, edges, backwards in mesh.rings:
        c[edges, vertices[:, None]] = 1 - 2 * backwards.astype(int)
    np.testing.assert_array_equal(c.T @ c, heat.operator())
    orientation = np.zeros(12, dtype=int)
    orientation[0] = 1
    for _ in range(12):
        for row in c:
            a, b = np.flatnonzero(row)
            if orientation[b]:
                a, b = b, a
            if orientation[a]:
                orientation[b] = -orientation[a] * row[a] * row[b]
    assert np.all(abs(orientation) == 1)
    sewn = c * orientation
    np.testing.assert_array_equal(sewn.sum(1), 0)
    left, right = np.where(np.triu(sewn.T @ sewn == -1, 1))
    assert len(left) == 30
    for sign, length in [(1, 8), (-1, 12)]:
        norm = ((sewn[:, left] + sign * sewn[:, right]) ** 2).sum(0)
        np.testing.assert_array_equal(norm, length)
    return mesh.ends, c


def higher_gains(info, ends):
    """The decoder reads the lower-home gain. Recover it here from the other end."""
    words = sphere._codes(info)[:, :3].astype(int)
    high = np.array([words[b, info["partners"][b].index(a)] for a, b in ends])
    return high // 27 - high // 3 % 3


def audit(panel, result):
    # Seeds enter this audit only after recording predictions. De-noise the
    # sealed channels with the actual errors, without evaluating any link update.
    signed = []
    no_gain = 0.0
    for key, (i, t, h) in panel.load():
        rng = np.random.default_rng(int(key))
        loads = np.array([0, 1, 1, 1, 1, 1, 2])[rng.integers(7, size=20)]
        np.testing.assert_array_equal(i["initial_loads"], loads)
        np.testing.assert_array_equal(i["ballots"], rng.permutation(20))
        assert bool(len(h)) == (0 in loads and 2 in loads)
        assert all(len(x) == len(h) for x in t.values())
        if not len(h):
            continue
        lo, hi = np.sqrt(6) * rng.normal(size=(2, 30))
        np.testing.assert_array_equal([t["lo"][0], t["hi"][0]], [lo, hi])
        first = t["rate"][0] - np.sqrt(3) * rng.normal(size=(12, 4))
        center = t["close"][0] - np.sqrt(3) * rng.normal(size=30)
        ends, c = orientation(i)
        gain = higher_gains(i, ends)
        # Project the *measured trace* of each ring onto the traceless generator.
        # 6/5 from the pentagon, 1/3 from the kick, then weights 2/5 and -3/5.
        force = -2 / 25 * c @ (2 * first[:, 1] - 3 * first[:, 3])
        np.testing.assert_allclose(force + gain, center, atol=2e-13, rtol=0)
        if len(h) < 2:
            continue
        signed.append(float(force @ np.sin((t["close"][0] - gain) / 3)))
        expected = center + np.sqrt(6) * rng.normal(size=(2, 30))
        np.testing.assert_allclose(
            [t["lo"][1], t["hi"][1]], expected, atol=2e-13, rtol=0
        )
        second = t["rate"][1] - np.sqrt(3) * rng.normal(size=(12, 4))
        # The central kick commutes with the two blocks. Remove only its
        # two scalar phases at the observed second trace, keeping the loop force.
        circulation = gain @ c
        a = (second[:, 0] + 1j * second[:, 1]) * np.exp(-1j * circulation / 9)
        b = (second[:, 2] + 1j * second[:, 3]) * np.exp(1j * circulation / 6)
        delta = second - np.column_stack([a.real, a.imag, b.real, b.imag])
        no_gain += np.sum(delta * (delta + 2 * (t["rate"][1] - second))) / 6
    np.testing.assert_allclose(
        signed, result["signed"]["full"]["scores"], atol=1e-12, rtol=0
    )
    assert no_gain == pytest.approx(
        result["likelihood"]["next_vs_no_gain"]["sum"], abs=1e-10
    )


def test_inputs_and_disjoint_receipts():
    active = set()
    for start, panel, name in [
        (202612220, random_runs, "heat"),
        (202612316, validation_runs, "validation"),
    ]:
        cases = json.loads(panel.BOOK.read_bytes())["cases"]
        assert list(cases) == list(map(str, range(start, start + 96)))
        for case in cases.values():
            token = case["seals"][0]["active_sha256"]
            assert token not in active
            active.add(token)
        audit(panel, json.loads((panel.HERE / (name + ".json")).read_bytes()))
    assert len(active) == 192
