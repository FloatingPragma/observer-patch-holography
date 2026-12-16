"""Check the charge ledger and stability independently of the column solver."""

import numpy as np
import pytest
from scipy.linalg import expm

from ..........dynamics import RATE, Sector
from . import geometry as geo
from . import modes, release, transport


@pytest.fixture(scope="module")
def bank():
    return geo.build()


def test_preserve_surface_and_charge(bank):
    d, c, v = geo.product(bank, 3, periodic=True)
    assert bank.divergence.shape == (4608, 6690) and len(bank.owners) == 1182
    assert (d @ c.T).nnz == (d @ v.T).nnz == 0
    assert (bank.divergence @ bank.face.T).nnz == 0
    # Compare one complete update on arbitrary identical horizontal records.
    rng = np.random.default_rng(2026120202)
    a = rng.normal(size=bank.divergence.shape[1])
    p = rng.normal(size=len(bank.area))
    flux = p-(bank.face @ a)/(9*bank.area)
    expected = a+bank.face.T @ flux
    state = np.r_[np.tile(a, 3), np.zeros(3*bank.divergence.shape[0])]
    q = np.tile(p, 3)-(c @ state)/(9*np.tile(bank.area, 3))
    r = np.zeros(v.shape[0])
    for _ in range(2):
        r -= v @ state/3
        state += (c.T @ q+v.T @ r)/2
    assert np.max(abs(state-np.r_[np.tile(expected, 3), np.zeros(3*4608)])) < 1e-13
    # An attempted transfer with only original outward sums has zero net per sheet.
    assert not bank.divergence.sum(axis=0).any()


def test_two_half_steps_and_short_mode():
    layer = geo.build(side=3, registered=False)
    d, c, v = geo.product(layer, 4)
    h = (c.T @ c).toarray()/9
    vertical = (v.T @ v).toarray()*2/3
    assert np.max(abs(h @ vertical-vertical @ h)) < 1e-13
    assert max(np.linalg.eigvalsh(h+vertical)) > 4
    assert d.shape[1]-np.linalg.matrix_rank(d.toarray()) == np.linalg.matrix_rank(h+vertical)
    for u, w in ((0., 20/3), (0., .1), (1., 8/3), (.45, 0.), (.2, .5)):
        single = np.array([[1., .5], [0., 1.]]) @ np.array([[1., 0.], [-w/2, 1.]])
        exact = single @ single @ np.array([[1., 0.], [-u, 1.]])
        np.testing.assert_allclose(exact, np.array(modes.step(u, w)).reshape(2, 2),
                                   rtol=0, atol=1e-14)
        _, x, y, z = modes.quadratic(u, w)
        form = np.array([[x, y], [y, z]])
        assert min(np.linalg.eigvalsh(form)) > 0
        symplectic = np.array([[0, 1], [-1, 0]])*(u+w)/transport.CHI
        assert np.max(abs(expm(symplectic @ form)-exact)) < 2e-13
    with pytest.raises(ValueError):
        modes.quadratic(0., 0.)


def test_compressed_field_matches_link_records():
    layer = geo.build(side=4, registered=False)
    d, c, v = geo.product(layer, 5)
    field = transport.Field.empty(layer, 5)
    rng = np.random.default_rng(148)
    for arr in (field.a, field.b, field.vertical):
        arr[:] = rng.normal(size=arr.shape)
    e, p = field.full()
    charge = d @ e
    before = field.norm()
    for _ in range(9):
        assert np.linalg.norm(c @ e) < 1e-12
        for _ in range(2):
            p -= v @ e/3
            e += v.T @ p/2
        field.step()
        x, y = field.full()
        assert np.max(abs(x-e))+np.max(abs(y-p)) < 1e-12
        assert np.max(abs(d @ e-charge)) < 1e-12
        assert abs(field.norm()-before) < 1e-9


def test_stores_and_paths(bank):
    prices = transport.calibration()
    for gate, _ in geo.GATES:
        site = bank.owners[gate]
        at_six = []
        for target, spacing in transport.SCHEDULES:
            static, profile = transport.surface(bank, site, target)
            seen = transport.measure(bank, site, target, spacing)
            assert abs(seen["first"]+.25) < 1e-14
            assert np.max(abs(profile-seen["column"])) < seen["tolerance"]
            for rate in prices.values():
                lo, hi = seen["field"]*rate
                assert lo < static*transport.CHI < hi < .03
                assert hi-lo < .00004
            assert seen["work"] > static > 0
            if target == 6:
                at_six.append(seen["work"])
        assert abs(at_six[0]-at_six[1])*transport.CHI > .03
        changed = transport.measure(bank, site, 6, 2, weight=3)
        assert abs(changed["first"]+.25) > 1
        static, _ = transport.surface(bank, site, 6)
        assert changed["field"][0] < static < changed["field"][1]
        # With field writes disabled all six deposits stay at the delivery value.
        frozen = transport.Field.empty(bank, 8)
        for t in range(6):
            frozen.transfer(site, t, 3)
        assert frozen.norm() == 54 > 10*static
    with pytest.raises(ValueError):
        transport.launch(bank, 0, 9, 1)


def test_tree_matching_without_oscillators():
    control = Sector([(10, 11)], {10: 5, 11: 0}, [0])
    d = np.array([[1.], [-1.]])
    assert np.allclose(d.T @ np.linalg.pinv(d @ d.T) @ d, np.eye(1))
    trial = np.array([[RATE, -RATE], [-RATE, RATE+9*transport.CHI]])
    np.testing.assert_allclose(expm(-1j*trial)[:, 0], control.evolve(1), atol=1e-13)


def test_free_recoil_and_electric_changes(bank):
    for gate, _ in geo.GATES:
        info = release.path(bank, bank.owners[gate])
        assert .118 < info["stay"] < .119
        assert abs(info["start"]+info["work"]-info["final"]-info["recovered"]) < 1e-12
        for seen in info["comparisons"].values():
            assert seen["error"] < seen["radius"] < .000023
            assert seen["electric"] < seen["limit"] < .000019
    for home in geo.HOMES:
        obs = release.recoil(home, -.25)
        assert obs["seen"][0] < obs["rate"][0] < RATE < obs["rate"][1] < obs["seen"][1]
        assert obs["speed2"][0] < 2/3 < obs["speed2"][1]
        assert .42439 < obs["from_recoil"][0] < 1/(3*RATE) < obs["from_recoil"][1] < .42444
