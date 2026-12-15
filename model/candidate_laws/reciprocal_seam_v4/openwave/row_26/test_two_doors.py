"""Independent sector enclosures for the two-ended experiment."""

from fractions import Fraction
import json

from flint import acb_mat, arb, ctx
import numpy as np
import pytest

from . import two_doors as d
from .test_return_clock import adj, eye, gate


def test_steady_source_without_order_randomization():
    n = d.rc.matched.n
    f = n.sweep()
    power = f
    x, y, z = map(n.swap, ("GH", "GI", "HI"))
    wanted = Fraction(1222993, 32997200)
    changes = [Fraction(0)] * 5
    for j, coef in enumerate((338597, 1113936, 609792), 1):
        a, b = power
        assert b.trace() == 0
        terms = [(b @ op).trace() for op in (x, y, z, x @ y + y @ x)] + [
            (a @ (x @ y - y @ x)).trace()
        ]
        for k, t in enumerate(terms):
            changes[k] += Fraction(int(t) * coef, 2062325 * 42 * 16**j)
        power = n.multiply(power, f)
    assert changes == [wanted] * 3 + [0, 0]
    np.testing.assert_allclose(
        d.SINE, np.array([1, 0, -1]) * float(wanted) / 2, atol=1e-16
    )


def project(v, n):
    return acb_mat([[int(j == i + n * v) for i in range(n)] for j in range(4 * n)])


def checked(s, cadence):
    u, n = gate(s)
    p, r = project(0, n), project(3, n)
    v = u**cadence
    q = eye(4 * n) - p * adj(p) - r * adj(r)
    t = q * v

    def hit(a, b):
        k = adj(b) * v * a
        return (adj(k) * k).trace().real / n

    op = adj(v) * r * adj(r) * v
    for _ in range(10):
        op += adj(t) * op * t
        t = t * t
    assert (adj(t) * t).trace().real < arb("1e-17")
    return hit(p, p), hit(p, r), (adj(p) * op * p).trace().real / n


@pytest.mark.parametrize("cadence", [1, 2, 5])
def test_intervals(cadence):
    data = d.rates(d.rc.ordered_gate(), cadence)
    with ctx.workprec(192):
        for j, s in enumerate([1, 0, -1]):
            direct = checked(s, cadence)
            for key, x in zip(
                ("return", "through", "eventual_I_to_V"), direct, strict=True
            ):
                assert abs(x - data[key][j]) < arb("1e-11")
    np.testing.assert_allclose(
        data["eventual_I_to_V"], data["eventual_V_to_I"], atol=1e-12, rtol=0
    )
    np.testing.assert_allclose(data["summed_inspections"], 4, atol=1e-12, rtol=0)
    if cadence == 1:
        assert data["eventual_I_to_V"] @ d.SWITCH < -0.052
    if cadence == 5:
        assert data["eventual_I_to_V"] @ d.SWITCH > 0.027


def test_phase_count_and_reflected_transfer():
    u = d.rc.ordered_gate()
    eye = np.eye(4)
    sym = np.kron(eye, np.ones(6) / np.sqrt(6))
    alt = np.kron(eye, np.array([1, -1, -1, 1, 1, -1]) / np.sqrt(6))
    us, ua = (x @ u @ x.T for x in (sym, alt))
    for k, i in np.ndindex(4, 4):
        num = k - i + int(i > 0) + int(k < 3)
        assert abs(ua[k, i] - (-1j) ** (3 - num) * us[k, i]) < 1e-13
    dual = np.diag([1, -1, 1, -1]) @ eye[::-1]
    np.testing.assert_allclose(
        dual @ us @ dual.T,
        np.exp(-3j * (3 / 108 + np.pi / 2)) * ua.conj().T,
        atol=1e-13,
        rtol=0,
    )


def test_held_gain_and_receipt():
    pair = d.rates(d.rc.ordered_gate(), 2)
    gain = d.gains(pair)
    assert np.linalg.norm(gain, 1) < 76
    for dp, dz in ((d.SINE, 3 * d.A * d.SINE[0]), (d.SWITCH, d.K)):
        assert gain @ [pair["return"] @ dp, pair["through"] @ dp] == pytest.approx(
            dz, abs=1e-12
        )
    assert pair["return"] @ d.SINE < -0.000269
    record = json.loads(d.OUT.read_bytes())
    current = d.report()
    for n, columns in record["inspections_every_n_sweeps"].items():
        for key, column in columns.items():
            for k, v in column.items():
                assert current["inspections_every_n_sweeps"][n][key][
                    k
                ] == pytest.approx(v, rel=0, abs=2e-10)
    assert record["dZ_gains_return_through"] == pytest.approx(gain, abs=2e-9, rel=0)
    assert record["manifest_sha256"] == d.rc.matched.n.reg.DIGEST


def sweep_factors(chi):
    """Split the idle electric phases at each edge independently."""
    from scipy.linalg import expm

    homes, edges, _ = d.rc.registration()
    sector = d.rc.Sector(edges, dict(zip(homes, (1, 2, 3, 0), strict=True)), (0, 0, 0))
    words = [tuple(w[sector.owners.index(i)] for i in homes) for w in sector.words]
    ids = [words.index(w[:v] + (0,) + w[v:]) for v in range(4) for w in d.rc.ORDERS]
    loc = np.arange(24) // 6
    z = np.eye(24, dtype=complex)
    pieces = []
    for edge in range(3):
        swap = np.eye(24)[sector.swaps[edge]][np.ix_(ids, ids)]
        field = chi * np.diag(loc <= edge)
        phase = expm(-1j * field)
        live = expm(-1j * (np.pi / 4 * (np.eye(24) - swap) + field))
        pieces.append(phase @ live @ phase)
        z = z @ expm(-1j * (1 - edge) * field)
    a, b, c = pieces
    f = c @ b @ a
    np.testing.assert_allclose(a @ c, c @ a, atol=1e-13, rtol=0)
    np.testing.assert_allclose(f @ f, c @ b @ c @ a @ b @ a, atol=1e-13, rtol=0)
    np.testing.assert_allclose(f @ (c @ b @ c), c @ b @ c @ f.T, atol=1e-13, rtol=0)
    return z @ f @ z.conj().T


def test_launch_offsets_and_fixed_volume_rank():
    u = sweep_factors(1 / 108)
    np.testing.assert_allclose(u, d.rc.ordered_gate(), atol=1e-13, rtol=0)

    def prob(k, out, start):
        a = np.linalg.matrix_power(u, k)[out, start]
        return np.trace(d.sectors() @ (a.conj().T @ a), axis1=-2, axis2=-1).real

    left, right = slice(6), slice(18, 24)
    for k in range(1, 12):
        np.testing.assert_allclose(
            prob(k + 2, left, right), prob(k, right, left), atol=1e-13, rtol=0
        )
        assert abs((prob(k, left, left) + prob(k, right, right)) @ d.SINE) < 1e-13

    def slopes(v):
        pair = d.rates(v, 2)
        return np.stack([pair["return"], pair["through"]]) @ np.stack(
            [d.SWITCH, d.SINE], axis=1
        )

    jac = slopes(u)
    assert -1.682e-5 < np.linalg.det(jac) < -1.680e-5
    assert np.linalg.svd(jac, compute_uv=False)[-1] > 2.69e-4
    np.testing.assert_allclose(
        slopes(sweep_factors(0)), [[0, 0], [-1 / 16, 0]], atol=1e-13, rtol=0
    )
    np.testing.assert_allclose(
        slopes(sweep_factors(-1 / 108)), jac * [1, -1], atol=1e-13, rtol=0
    )
