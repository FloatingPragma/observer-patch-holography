"""One local reset or one common change of frame. Test against actual turn prices."""

from itertools import permutations
import json
import numpy as np
import pytest
from . import overlap_pressure as o, bend_action as act
from . import one_visit


def swap(i, j):
    return o.EYE.reshape((3,) * 8).swapaxes(i - 1, j - 1).reshape(81, 81)


def test_independent_zero_and_action():
    # The analyser is symmetric in the last three arguments. Integer
    # contraction over 4 proves the coefficient without numerical phases.
    full = sum(
        o.EYE.reshape((3,) * 8).transpose(0, *p, 4, 5, 6, 7).reshape(81, 81)
        for p in permutations((1, 2, 3))
    )
    reduced = full.reshape(27, 3, 27, 3).trace(axis1=1, axis2=3)
    np.testing.assert_array_equal(np.kron(reduced, o.ONE), 5 * (o.EYE + swap(2, 3)))
    np.testing.assert_array_equal(o.R, swap(2, 3) @ swap(1, 2))
    for cut in ("A", "B"):
        w = o.REV @ o.scores(cut)[:, :30]
        np.testing.assert_allclose(w @ w.conj().T, full / 6, atol=1e-14, rtol=0)
        f = o.scores(cut)[:, :54]
        band = f @ f.conj().T
        for op in [o.R] + [o.common(*setting) for setting in o.SETTINGS]:
            np.testing.assert_allclose(op @ band, band @ op, atol=1e-14, rtol=0)
    for angles, pair in zip(o.settings(), ((2, 3), (1, 3), (1, 2)), strict=True):
        want = 5 * (o.EYE + swap(*pair)) / 18
        np.testing.assert_allclose(angles.mean(0), want, atol=1e-14, rtol=0)
    # Two successive unread local questions in unbiased bases erase site 4
    # for arbitrary inputs. Use adjoints to check all columns at once.
    q = full / 6
    for u in list(one_visit.bases())[:2]:
        ps = [np.kron(np.eye(27), np.outer(x, x.conj())) for x in u.T]
        q = sum(p @ q @ p for p in ps)
    np.testing.assert_allclose(q, o.settings()[0].mean(0), atol=1e-14, rtol=0)


def test_stress_and_flux_prices():
    saved = json.loads(o.OUT.read_bytes())
    report = json.loads(json.dumps(o.report()))

    def decoded(read):
        return np.array(
            [
                o.decode(
                    np.array(side["f"]) / o.SCALE, np.array(side["zero"]) / o.SCALE, cut
                )
                for side in read
            ]
        )

    cut = "B"
    for tag in ("reference", "early"):
        np.testing.assert_allclose(
            decoded(saved[tag]), decoded(report[tag]), atol=4e-10, rtol=0
        )
    base = decoded(saved["reference"])
    early = decoded(saved["early"])
    assert np.all(base[:, 1] > 0.02739) and np.all(early[:, 1] < -0.04987)
    np.testing.assert_allclose(base[:, 0], early[:, 0], atol=1e-12, rtol=0)
    assert np.max(abs(base[:, 2] - base[:, 4])) > 0.04
    np.testing.assert_allclose(early[:, 2:], 0.14888055, atol=1e-8, rtol=0)
    for j, sign in enumerate((1, -1)):
        p, q, current, stress = act.reading(act.raw(sign))
        old = None
        for t in range(5):
            cut = "BA"[t % 2]
            x = decoded(saved["pulse"][j][t])
            np.testing.assert_allclose(
                x, decoded(report["pulse"][j][t]), atol=4e-10, rtol=0
            )
            if t < 4:
                np.testing.assert_allclose(x[:, 0], q[t, 2:4], atol=4e-10, rtol=0)
                if t > 0:
                    np.testing.assert_allclose(
                        x[:, 1], stress[t - 1, 2:4], atol=4e-10, rtol=0
                    )
                if t % 2 == 0:
                    np.testing.assert_allclose(x[:, 2], p[t, 2], atol=4e-10, rtol=0)
            if old is not None:
                dl, dr = x[:, 0] - old[:, 0]
                if t % 2:
                    np.testing.assert_allclose(
                        [dl, -dr], current[t - 1, [1, 3]], atol=9e-10, rtol=0
                    )
                else:
                    np.testing.assert_allclose(
                        [-dl, dr], current[t - 1, 2], atol=9e-10, rtol=0
                    )
                    np.testing.assert_allclose(
                        old[:, 4], p[t - 1, [1, 3]], atol=4e-10, rtol=0
                    )
            old = x
    assert set(saved) == set(report)
    assert all(
        saved[k] == report[k]
        for k in ("level", "seed", "manifest_sha256", "settings", "scale")
    )
    with pytest.raises(ValueError):
        o.decode(np.zeros(4), np.zeros((3, 9)), "A")


def test_roundoff_is_local_to_projected_rates(monkeypatch):
    # A dark flag from the Linux contraction was −2**−56. Model both
    # endpoints deterministically, independent of the local BLAS library.
    tol = 2.0**-56
    settings = np.zeros_like(o.settings())
    settings[0, 0, 0, 0] = -tol
    settings[0, 1, 0, 0] = np.nextafter(1.0, 2.0)
    monkeypatch.setattr(o, "settings", lambda: settings)
    rho = np.zeros_like(o.EYE)
    rho[0, 0] = 1.0
    f, flags = o.terminal(rho, "B")
    np.testing.assert_array_equal(flags[0, :2], [0, 1])
    assert np.all(np.isfinite(o.decode(f, flags, "B")))
    # Imported readings must still pass the original strict validation.
    flags[0, 0] = -tol
    with pytest.raises(ValueError):
        o.decode(f, flags, "B")
    for invalid in (-1e-12, 1 + 1e-12, np.nan, np.inf):
        settings[0, 0, 0, 0] = invalid
        with pytest.raises(ValueError, match="projected probability"):
            o.terminal(rho, "B")


def test_permutations_alone():
    sing = np.zeros((3, 3))
    sing[0, 1] = 1
    sing[1, 0] = -1
    first = np.kron(sing.ravel(), sing.ravel()) / 2
    for ket, price in ((first, 0.25), (swap(2, 4) @ first, 1.0)):
        rho = np.outer(ket, ket)
        f, w = o.terminal(rho, "B")
        assert np.all((0 <= w) & (w <= 1))
        assert w.min() < 1e-14
        assert abs(o.decode(f, w, "B")[2] - price) < 2e-14
        for perm in permutations(range(4)):
            r = ket.reshape((3,) * 4).transpose(perm).ravel()
            for cut in "AB":
                rate = abs(o.scores(cut).conj().T @ r) ** 2
                np.testing.assert_allclose(
                    np.add.reduceat(rate, [0, 30, 54, 78]),
                    [0, 0.5, 0.5, 0],
                    atol=1e-14,
                    rtol=0,
                )


def test_terminal_probabilities_and_strict_decoder():
    # Pass and miss eigenvectors of the first frame, and a complex mixture.
    u = o.REV @ o.scores("B")
    v = (u[:, 0] + 1j * u[:, -1]) / np.sqrt(2)
    mix = np.column_stack((v, u[:, 1])) / np.sqrt(2)
    for x in (u[:, :1], u[:, -1:], mix):
        rho = x @ x.conj().T
        f, flags = o.terminal(rho, "B")
        assert np.all((0 <= flags) & (flags <= 1))
        expected = np.einsum("hkij,ji->hk", o.settings(), rho).real
        np.testing.assert_allclose(flags, expected, atol=1e-14, rtol=0)
        o.decode(f, flags, "B")
        for invalid in (-np.finfo(float).eps, 1 + np.finfo(float).eps):
            flags[0, 0] = invalid
            with pytest.raises(ValueError):
                o.decode(f, flags, "B")
