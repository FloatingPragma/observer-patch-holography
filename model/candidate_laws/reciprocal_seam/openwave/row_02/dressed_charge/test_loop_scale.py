"""Cross-check the loop scale with oscillator exponentials and the response sum."""
import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import loop_scale as c


def test_number_space_translation_and_closed_path():
    create = np.diag(np.sqrt(np.arange(1, 25)), -1)
    v, nu, z = c.circuit("lower", 9)
    assert min(nu) > 2 and np.ptp(v) > .25
    assert np.linalg.norm(z.sum(axis=0)) > .5
    for x in z.flatten():
        np.testing.assert_allclose(c.displacement(x, 7),
                                   expm(x*(create-create.T))[:8, :8], atol=2e-15, rtol=0)
    # Reversing the compensating motion cannot be hidden in a scalar shift.
    other, _, kick = c.circuit("lower", 8)
    np.testing.assert_allclose(kick, z)
    # Ground field computed independently from the nodal Laplacian.
    links = [(i, (i+1) % 6) for i in range(6)]+[(0, 6), (6, 7), (7, 8), (8, 9), (9, 1)]
    div = np.array([np.eye(10)[i]-np.eye(10)[j] for i, j in links]).T
    green = np.linalg.pinv(div@div.T)
    for seat, profile in ((9, v), (8, other)):
        charge = np.ones((6, 10))
        charge[:, :6] = -3*np.eye(6)
        charge[:, seat] = 0
        np.testing.assert_allclose(np.diag(charge@green@charge.T)/36, profile, atol=1e-14)
    assert abs(np.ptp(other-v)-1/42) < 1e-14


def test_high_occupations_and_all_six_edges():
    case = c.CASES[0]
    op = c.operator(case, 4)
    for phi in (0., .02):
        a = c.analysis(op, phi)
        fine = c.analysis(c.operator(case, 8), phi)
        assert a["value"]-a["radius"] < fine["value"] <= a["value"]+c.GUARD
        assert fine["values"][1]-a["value"] >= a["gap"]
        # A gauge change moving all the phases to the closing bond must agree.
        diag, t, _, _, _, gain = op
        link = t.astype(complex)
        link[:len(t)//6, -len(t)//6:] *= np.exp(6j*phi)
        twisted = np.diag(diag)-gain/2*(link+link.conj().T)
        np.testing.assert_allclose(np.linalg.eigvalsh(twisted), a["values"],
                                   atol=1e-12, rtol=0)


def response(case):
    """Higher cutoff, no twists. Second-order spectral perturbation at the origin."""
    op = c.operator(case, 9)
    _, t, _, _, _, gain = op
    a = c.analysis(op, 0)
    f = a["vector"].real
    current = gain*(t-t.T)@f/2
    k = gain*f@t@f
    gaps = a["values"][1:]-a["value"]
    return k-2*np.sum(abs(current@a["vectors"][:, 1:])**2/gaps)


def test_both_inverses_and_the_support_control():
    fits = []
    for case in c.CASES:
        row = c.run(case)
        low, high = row["inverse"]
        assert low < response(case) < high
        assert row["tail"] < 1e-7
        fits.append(row)
    charged, moved, neutral, half = fits
    assert half["inertia"][0] > 3.5
    assert charged["inertia"][0] > moved["inertia"][1] > 1.2
    assert neutral["inertia"][0] < 1 < neutral["inertia"][1]
    assert np.min(charged["tag_weights"]) > .01 > charged["sine"]
    expected = [[.5, 0, 0]]*2
    np.testing.assert_allclose(neutral["tag_weights"], expected, atol=1e-13)
    for phi, row in zip(c.TWISTS, neutral["records"], strict=True):
        exact = np.exp(-1j*c.DURATION*(1-np.cos(phi)))
        assert abs(complex(*row["projected_overlap"])-exact) < 1e-9


def test_detector_does_not_read_the_line_fit():
    row = c.run(c.CASES[0])
    records = row["records"]
    for bank in records:
        del bank["prediction"], bank["projected_overlap"]
    assert c.infer(records, row["tail"])["inertia"] == row["inertia"]
    with pytest.raises(ValueError, match="Incomplete"):
        c.infer(records[:-1], row["tail"])
    records[0]["counts"] = [c.SHOTS//2]*2
    with pytest.raises(ValueError, match="visibility"):
        c.infer(records, row["tail"])
    records[0]["counts"] = [-1, 1]
    with pytest.raises(ValueError, match="quadrature"):
        c.infer(records, row["tail"])


def test_even_extrapolator():
    for k in range(4):
        assert abs(c.WEIGHTS@np.arange(1., 5.)**(2*k)-int(k == 0)) < 1e-12
    with pytest.raises(ArithmeticError, match="separation"):
        c.extrapolation(1, .01)
