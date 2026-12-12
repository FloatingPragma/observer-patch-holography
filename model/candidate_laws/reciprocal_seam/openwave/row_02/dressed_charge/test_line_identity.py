"""Independent spectral, route and neutral-marker controls for the same line."""

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import line_identity as li


def test_authenticated_chart_and_schedule():
    panels = li.run()
    assert [z["kick_cost"] for z in panels["lines"]] == [9369, 10410]
    assert [z["p_minus"] for z in panels["exchange"]] == [0, 0, .5]


@pytest.mark.parametrize("vacant", (False, True))
def test_dispersion_and_return(vacant):
    panel = li.line(vacant)
    f = np.array(panel["frequencies"])
    p = np.array(panel["probabilities"])
    u = np.cos(np.pi*np.arange(1, 5)/10)
    np.testing.assert_allclose(f[:4]**2, u**2+1/24**2, atol=1e-14)
    np.testing.assert_allclose(f[4], 1/24)
    assert min(abs(f[np.arange(9) != 4]-1/24)) > .27
    assert np.count_nonzero(abs(f[:, None]+f-1/12) < .058) == 1
    assert panel["kick_cost"] == (10 if vacant else 9)*sum(li.source.squares(True, vacant))
    assert p[4] == pytest.approx(9/25)
    np.testing.assert_allclose(p[1::2], 0, atol=1e-24)
    np.testing.assert_allclose(p[[0, 2, 6, 8]], 4/25*(1+1/(24*f[[0, 2, 6, 8]])))
    assert np.sum(p[:4]) == pytest.approx(.3016833487555)
    h = li.empty_arm.scale(0, 1, vacant)[0]
    h += np.diag([8]+[16]*7+[8]) if vacant else 0
    r = li.empty_arm.R
    predicted = abs(r @ expm(-1j*h/3) @ r)**2
    assert predicted == pytest.approx(.094716320811289 if vacant else 1)
    assert panel["contrast_one_step_return"] == pytest.approx(predicted)


def test_two_copy_arms(monkeypatch):
    original = li.move
    writes = []

    def checked(word, meter, i, j):
        if not writes:
            readings = meter.divergence()
            writes.append({k: li.CHARGE_THIRDS[v]-readings[k] for k, v in word.items()})
        original(word, meter, i, j)
        assert meter.divergence() == {k: li.CHARGE_THIRDS[v]-writes[0][k] for k, v in word.items()}
        writes.append((i, j))

    monkeypatch.setattr(li, "move", checked)
    for vacant, marked, n, cost in ((False, False, 84, 45368), (True, False, 94, 49298),
                                     (True, True, 84, 45368)):
        writes.clear()
        record = li.exchange(vacant, marked)
        assert (record["steps"], record["cost"]) == (n, cost)
        assert record["mismatch"] == ([8, 9] if marked else [])
        assert record["p_minus"] == (.5 if marked else 0)
        assert len(writes) == 2*n+1
        for offset in (1, 1+n):
            origins = {k: k for k in writes[0]}
            for i, j in writes[offset:offset+n]:
                origins[i], origins[j] = origins[j], origins[i]
            moved = {k: v for k, v in origins.items() if k != v}
            other = 262 if vacant and not marked else 8
            assert moved == ({other: 9, 9: other, 10: 154, 154: 10} if offset == 1 else {})


def test_wrong_route_is_rejected(monkeypatch):
    x, y = li.signed_fork.ROUTES
    monkeypatch.setattr(li.signed_fork, "ROUTES", (y, x))
    with pytest.raises(ValueError, match="origin"):
        li.exchange()
