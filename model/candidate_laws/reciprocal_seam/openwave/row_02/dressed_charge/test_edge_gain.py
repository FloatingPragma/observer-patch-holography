"""Independent propagation, inverse and withheld pole checks."""

from fractions import Fraction

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import edge_gain as g


def test_filter_and_full_contact():
    # Build the two-wait average directly by repeated squaring.
    nominal = g.edge.jacobi(11)/36
    waves = g.scores("unit")
    refs = g.windows()
    for panel in (0, 1, 43, 44, 57, 87):
        if panel < 44:
            h = np.diag(g.edge.costs(11)[panel:panel+2])/36
            h += np.array([[1., -1], [-1, 1]])/6
            i, j = panel, 0
        else:
            h = nominal
            i = j = np.argmax(g.design()[0][panel-43])
        unit = np.eye(len(h))
        u = expm(-1j*(h-unit*refs[panel]/10**6))
        avg, step, n = unit, u, 1
        while n < g.WIDTH:
            avg = avg@(unit+step)/2
            step = step@step
            n *= 2
        for row, t in ((0, 0), (1, 1), (6, 32)):
            z = (avg@avg@np.linalg.matrix_power(u, t))[j, j]
            z *= np.exp(-1j*(g.loading()[i]/108+t*refs[panel]/10**6))
            np.testing.assert_allclose(z, complex(*waves[46+panel, row]), atol=2e-10, rtol=0)


def negative_pivots(case, x):
    """Count levels below x in the exact perturbed pencil via rational LDL."""
    step = Fraction(1, 2**68)
    gain = [1+step*int(case == "shared")]*44
    if case == "open_only":
        gain[1] -= step
    previous, count = Fraction(1), 0
    for i, t in enumerate(g.edge.costs(11)):
        diagonal = Fraction(int(t), 36)+(step/3 if i == 1 and case == "bias" else 0)
        left = gain[i-1]/6 if i else 0
        right = gain[i]/6 if i < 44 else 0
        previous = diagonal+left+right-Fraction(x)-left**2/previous
        count += previous < 0
    return count


@pytest.mark.parametrize("case", g.CASES)
def test_all_gains_and_withheld_energy(case):
    samples = g.counts(case)
    r = g.infer(samples)
    assert samples.shape == (134, 102, 2)
    assert abs(r["neutral_shift"]) < r["rate_error"] < 2e-31
    step = 2.**-68
    bias, change = np.zeros(45), np.zeros(44)
    if case == "bias":
        bias[1] += step/3
    if case == "shared":
        change += step
    assert max(abs(r["diagonal_shifts"]-bias)) < r["rate_error"]
    assert max(abs(r["isolated_shifts"]-change)) < r["isolated_error"]
    if case == "open_only":
        change[1] -= step
    assert max(abs(r["open_shifts"]-change)) < r["open_error"] < 3e-26
    lo, hi = r["predicted"]
    assert negative_pivots(case, lo) == 0 and negative_pivots(case, hi) == 1
    assert hi-lo < 2e-27 and (hi < 0) == (case == "open_only")


def test_export_radius_includes_rounding_of_an_isolated_gain():
    with g.mp.workdps(75):
        drift = g.mp.mpf("1.234567890123456789e-9")
        samples = g.counts("unit")
        v = g.operator("unit")[0]
        ref = g.mp.mpf(g.windows()[0])/10**6
        d, w = g.narrow(v[0], v[1], 1+drift)
        phase = np.exp(-1j*g.loading()[0]/108)
        z = phase*sum(float(a)*g.weight(x-ref)*g.wave(x) for a, x in zip(w, d, strict=True))
        rng = np.random.default_rng(42)
        samples[g.N+1] = rng.binomial(g.SHOTS, (1+np.column_stack([z.real, z.imag]))/2)
        result = g.infer(samples)
        assert abs(result["isolated_shifts"][0]-drift) < result["isolated_error"] < 1e-24


def test_lost_and_incompatible_counts():
    panel = g.counts("unit")
    with pytest.raises(ValueError, match="Incomplete"):
        g.infer(panel[1:])
    panel[-1, -1] = g.SHOTS-panel[-1, -1]
    with pytest.raises(ValueError, match="doubled"):
        g.infer(panel)
    panel[-1, -1] = g.SHOTS//2
    with pytest.raises(ValueError, match="visibility"):
        g.infer(panel)


def test_hidden_diagonal_can_reverse_only_the_unmeasured_level():
    """Counterexample if the held electric terms do not transfer to the open path."""
    import mpmath as mp

    with mp.workdps(75):
        a = mp.matrix(g.edge.jacobi(11).tolist())/36
        x = g.operator("unit")[2][0]
        b = mp.zeros(45, 44)
        for i in range(44):
            b[i, i] = mp.sqrt(a[i, i]-x-(b[i, i-1]**2 if i else 0))
            b[i+1, i] = a[i+1, i]/b[i, i]
        assert mp.mnorm(a-b*b.T-x*mp.eye(45), mp.inf) < 1e-50
        c = b.copy()
        for i in range(44):
            c[i+1, i] = -mp.sqrt(b[i, i]**2+b[i+1, i]**2+2*x-c[i, i]**2)
            if i < 43:
                c[i+1, i+1] = b[i+1, i]*b[i+1, i+1]/c[i+1, i]
        assert mp.mnorm(c.T*c-b.T*b-2*x*mp.eye(44), mp.inf) < 1e-60
        change = c*c.T-x*mp.eye(45)-a
        assert max(abs(sum(change[i, j] for j in range(45))) for i in range(45)) < 1.18e-22
        assert max(6*abs(change[i, i+1]) for i in range(44)) < 2.36e-22


def test_drift_in_early_neutral_counts_invalidates_the_rate():
    samples = g.counts("unit")
    delta = g.read(samples)[1]*2**g.POWER - 1e-10
    initial = complex(*(2*samples[0, 0]/g.SHOTS-1))
    # Two adjacent residuals near 2.6 radii each evade a pairwise test.
    for j, angle in enumerate((1/3-1.95*delta, 2/3-1.3*delta), start=1):
        z = initial/abs(initial)*np.exp(-1j*angle)
        samples[0, j] = np.rint(g.SHOTS*(1+np.array([z.real, z.imag]))/2).astype(int)
    with pytest.raises(ValueError, match="doubled"):
        g.read(samples)
