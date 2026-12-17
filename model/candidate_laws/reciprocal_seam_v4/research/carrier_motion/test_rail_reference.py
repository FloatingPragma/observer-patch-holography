"""Check the changed clock reference independently of blind-source labels."""

import json

import numpy as np
from flint import ctx
from scipy.linalg import schur

from . import rail_reference as ref
from . import strand_motion
from .test_motion import same, saved


def test_replay():
    same(json.loads(json.dumps(ref.make())), saved("rail_reference"))


def test_independent_known_preparations():
    _, _, rail = ref.tomo.load()
    sector = ref.tomo.clock.sector(rail)
    indices = np.array(sector.words)[
        :, [sector.owners.index(q) for q in rail["guide"]]
    ].argmax(0)
    U = strand_motion.unitary(sector)[np.ix_(indices, indices)]
    T, V = schur(U, output="complex")
    ix = np.argsort(-(abs(V[0]) ** 2))
    z, V = np.diag(T)[ix], V[:, ix]
    ranks = saved("rail_clock")["panels"]["P"]["rank_in_principal_order"]
    with ctx.workprec(192):
        M, H, W, _ = ref.calibration(ref.tomo.apparatus(rail), ranks)
    assert not set(ref.HOLD).intersection(ref.tomo.FREE)
    assert set(ref.HOLD).union(ref.tomo.FREE) == set(range(1024))
    times = (z / abs(z))[None, :] ** np.arange(1024)[:, None]
    transfer = (times * V[0]) @ V.conj().T
    for B in (
        np.eye(11)[:, :1],
        np.exp(1j * np.arange(11)[:, None] * np.array([0.3, 0.7, 0.9])),
    ):
        launch = B / np.linalg.norm(B)
        flipped = launch.copy()
        flipped[0] *= -1
        p, q = [(abs(transfer @ r) ** 2).sum(1) for r in (launch, flipped)]
        rho = V.conj().T @ launch
        rho = rho @ rho.conj().T
        expected = rho.diagonal().real
        y = np.r_[1, p[ref.tomo.FREE], q[ref.tomo.FLIP]]
        w = M @ y
        np.testing.assert_allclose(w[:11], expected, atol=5e-11, rtol=0)
        np.testing.assert_allclose(
            W @ np.r_[1, p, q], expected[[0, 7]], atol=5e-11, rtol=0
        )
        C = V[0, 0].conj() * V[0, 7] * rho[7, 0]
        assert abs(complex(*w[11:]) - C) < 5e-11
        assert abs(complex(*(H @ np.r_[1, p[ref.HOLD]])) - C * z[7] / z[0]) < 5e-11


def test_distinction_between_clock_and_source():
    result = saved("rail_reference")
    assert result["G_gap"][0] > 2.29
    assert result["minimal_gap"][1] < -0.01
    assert result["extended_gap"][1] < -0.022
    assert result["phase"][0] > 0.205
    assert result["signed_ratio_to_G"][1] < -90
    for rec in result["panels"].values():
        assert rec["magnitude"][0] > 0.00464
        assert rec["minimal"]["difference"][0] > 0
        assert min(x[0] for x in rec["weights"]) > 0
