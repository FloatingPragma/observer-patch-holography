"""Independent finite tensor product, analytic bulk, contact and sign checks."""

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse import diags, eye, kron

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import scatter, scatter_window as w


@pytest.mark.parametrize("contact", [1., .5])
def test_tensor_product_without_coincidence(contact):
    n = w.N
    lap = np.diff(np.eye(n), axis=0)
    upper = lap.T@lap/2
    lower = upper-np.diag(np.arange(n) % 2)/12
    h = (kron(lower, eye(n))+kron(eye(n), upper)).tocsr()
    indices = n*w.L+w.U
    h = h[indices][:, indices]
    ab = abs(w.L-w.U) == 1
    reverse = w.INDEX[w.U, w.L]
    contact_part = diags(ab.astype(float))@eye(len(ab), format="csr")[reverse]
    h += diags(ab*(contact/2-1))-contact/2*contact_part
    assert np.max(abs(h-w.generator(contact))) < 1e-14


def test_the_strict_partners_and_all_pulse_normalizations():
    path, _, _, word, _ = w.two_stock()
    assert path[30:34] == (5010, 5022, 5017, 5019)
    assert [word[i] for i in path] == [4, 5]+64*[0]
    for r in w.ANGLES:
        a, s = w.columns(r)
        np.testing.assert_allclose((a.conj().T@a).toarray(), np.diag(s*s), atol=1e-12)
    assert abs(w.generator()).sum(axis=1).max() <= 5


def test_compact_probes_recover_infinite_bulk():
    for r in w.ANGLES:
        for p in (np.pi/2+r, -1.6, -1.4):
            h = np.diag([2., 2.-1/12])-np.cos(p)*np.eye(2)-np.cos(r-p)*scatter.X
            got, s = w.probe(r, p)
            assert max(s) < 13
            np.testing.assert_allclose(got*s, expm(-1j*h/3), rtol=0, atol=1e-9)


def test_separated_and_adjacent_records_select_different_information():
    r = .5
    def trial(contact):
        a = w.responses(contact)@w.columns(r)[0]
        return w.recover(r, a*np.exp(-1j*r*w.L[w.ROW, None]))[0]

    base, changed = trial(1.), trial(.5)
    assert abs(base["angle"]-changed["angle"]) < 1e-11
    assert changed["reflected"]-base["reflected"] > .3
    for gain, result in [(1., base), (.5, changed)]:
        assert abs(result["reflected"]-scatter.match(r, gain).reflected.weight) < .003


def test_independent_direction_brackets_and_held_sharp_receiver():
    rows = w.run()
    for r, row in zip(w.ANGLES, rows, strict=True):
        check = row["check"]
        fit = row["recovered"]
        solution = scatter.match(r)
        assert abs(solution.reflected.weight-fit["reflected"]) < .002
        assert abs(fit["flux"]-1) < .002
        assert check["bearings"][0] < solution.reflected.p < check["bearings"][1]
        assert check["band"][0] < 1/24 < check["band"][1]
        assert 1e-6 < check["error"] < .00002
        assert row["sharp"]["full_residual"] > .45
        good, bad = row["sharp"]["controls"]
        assert good["discrepancy"] < row["sharp"]["uncertainty"]
        assert bad["discrepancy"] > 30*row["sharp"]["uncertainty"]
    assert rows[-1]["check"]["linear"][0] > rows[0]["check"]["linear"][1]


def test_reject_incomplete_counts_or_wrong_direction():
    with pytest.raises(ValueError, match="Incomplete"):
        w.table(.5, np.zeros(2))
    with pytest.raises(ArithmeticError, match="crossing"):
        w.bracket(.5, -1.56, np.random.default_rng(42))
