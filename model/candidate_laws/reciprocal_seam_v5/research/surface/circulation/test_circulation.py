"""Tests of the two readers, exact return group, restricted motion and controls."""

import numpy as np
import pytest
from scipy.sparse.linalg import expm_multiply

from . import axes, boundary, delivery, lattice, motion, order, reflection, walk, window
from . import ruler, uncorrected
from ..dipole import field
from ..dipole.return_path import LENGTH


def test_axial_reading_and_mirror():
    np.testing.assert_allclose(axes.meter(axes.RAYS), axes.AXES, atol=1e-14)
    np.testing.assert_allclose(axes.meter(-axes.RAYS), axes.AXES, atol=1e-14)
    assert np.max(np.linalg.norm(axes.fitted()-axes.AXES, axis=1)) < 2e-6
    assert np.linalg.matrix_rank(axes.BOUNDARY) == 19
    assert len(axes.turns()) == 60
    images = set()
    for perm, rot in axes.turns():
        images.add(tuple(perm[:2]))
        np.testing.assert_allclose(axes.meter(axes.RAYS[list(perm)]), axes.AXES @ rot, atol=1e-14)
    assert len(images) == 60
    assert sum(perm[0] == 0 for perm, _ in axes.turns()) == 5
    assert not np.any(field.INCIDENCE @ axes.LIFT)
    d = window.DIRECTIONS
    np.testing.assert_allclose(d.T @ d, 10*np.eye(6), atol=1e-14)
    np.testing.assert_allclose(np.linalg.norm(axes.OTHER, axis=1), 1.)


def test_pulse_order_and_voltage():
    assert order.openings() == [30, 31]
    first, _ = order.read(30)
    second, _ = order.read(31)
    np.testing.assert_allclose(first @ second, np.eye(3), atol=1e-14)
    with pytest.raises(ValueError):
        order.fit(np.zeros((2, 3)))
    for _, rot in axes.turns():
        inferred, separation = order.fit(order.gain()*axes.AXES[:2] @ rot)
        assert separation > .01
        np.testing.assert_allclose(inferred, rot, atol=1e-14)
    for count, stock, current in walk.paths():
        got = walk.check(count, stock, current, first)
        assert got["error"] < .01
        assert abs(got["mean_square"]/(2*count)-1) < .02
        for side, rotation in enumerate((second, first)):
            i = np.flatnonzero(stock//12 == side)[0]
            key = current[i, side].astype(int)
            vector, paid = order.compare(key, int(stock[i] % 12), rotation)
            assert paid > 0
            assert np.linalg.norm(vector)**2 <= 10*(key @ key)+1e-10


def test_invisible_field():
    route = axes.hidden(3)
    current = np.zeros(30, dtype=int)
    for n in range(1, 5):
        current, prices = axes.transport(route, current)
        assert sum(prices) == 3*(2*n-1)
        assert not np.any(current @ axes.LIFT)
        assert current @ current == 6*n*n
        probe, _ = axes.probes(3, current)
        np.testing.assert_array_equal(probe, axes.BOUNDARY @ current)
        np.testing.assert_allclose(axes.decode(probe), 0, atol=1e-13)


def test_exact_return_and_two_distinct_scales():
    assert lattice.certify().shape == (12, 6)
    assert lattice.return_counts(6) == [55, 3030, 167200, 9241420, 511615500, 28368979860]
    for axis in np.eye(6):
        t = walk.twist(.001*axis, window.DIRECTIONS)
        scale = (1-np.linalg.eigvalsh(t)[-1])*72e6
        assert abs(scale-1) < 1e-6
    for v in (np.zeros(6), lattice.BASIS[1], 3*lattice.BASIS[3]):
        x, y = window.read(v)
        np.testing.assert_allclose(window.read(reflection.conjugate(v))[1], x, atol=1e-12)
        for radius in (0, 1, 3, 6.5, 13):
            assert window.inside(v, radius) == (np.linalg.norm(y) <= radius)
    with pytest.raises(ValueError):
        window.inside(np.zeros(6), 1.1)


def test_rounding_and_work():
    assert 6.4 < window.rounding_certificate() < 6.5
    for radius in (6.5, 13, None):
        result = window.survey(radius)
        assert result["reached"] == result["attempted"] == 127
        assert result["miss"] < 2
        assert result["last"]["stored"] == 26521.5
        assert result["last"]["net"] == 0
        assert result["last"]["extra"] == 12905
    assert window.survey(3)["reached"] == 1
    for root in motion.ROOTS:
        for i, j in field.EDGES:
            for a, b in ((i, j), (j, i)):
                net, positive, _ = window.corrected(a, b, root)
                assert net == (LENGTH[root, b]-LENGTH[root, a])/2
                assert positive >= net


def test_twist_and_counts():
    for charged in (True, False):
        for root in motion.ROOTS:
            value = motion.minimum(root, charged)[0][0]
            h = motion.curvature(root, charged)
            assert min(np.linalg.eigvalsh(h)) > 1.3
            if not charged:
                np.testing.assert_allclose(h, 5*motion.RATE/3*np.eye(6), atol=1e-13)
            for unit in np.eye(6):
                q = .001*unit
                e = np.linalg.eigvalsh(motion.generator(q, root, charged))[0]
                assert abs(2*(e-value)/1e-6-unit @ h @ unit) < 1e-6
            for uniform in (False, True):
                read = motion.slopes(root, charged, uniform)
                assert abs(read["phase"]-value) < read["error"]
                for i, (slope, err) in enumerate(read["slopes"]):
                    axis = (motion.LONG, motion.TRANS, np.cross(motion.LONG, motion.TRANS))[i//2]
                    q = np.zeros(6)
                    q[3*(i % 2):3*(i % 2)+3] = .12*axis
                    e = np.linalg.eigvalsh(motion.generator(q, root, charged))[0]
                    assert abs(2*(e-value)/.12**2-slope) < err
    with pytest.raises(ValueError):
        motion.estimate(np.ones(6), 3, True, True, 0)


def test_blocked_face():
    for radius in (6.5, 13):
        bound = boundary.bottom(radius)
        assert 0 < bound["live"] < .1 < .13 < bound["fixed"]
        report = boundary.read(radius, True)
        assert report["degree"] == 3
        a, b = report["reports"]
        assert abs(a["sampled"][0]-b["sampled"][0]) > .25


@pytest.mark.parametrize("root", motion.ROOTS)
@pytest.mark.parametrize("charged", [True, False])
def test_two_prices_and_switch(root, charged):
    bank = reflection.build(1, root=root, charge=charged)
    read = delivery.work(bank)
    assert read["chance"] < .09
    assert read["rejected"] > read["switch"]
    predicted = motion.minimum(root, charged)[0][0]*delivery.SCALE
    assert abs(read["work"]-predicted) < read["radius"] < .001
    assert abs(read["prediction"]-predicted) < 1e-11
    for preload in ((-3, 0, 3) if charged else (0,)):
        record = delivery.phase(root, preload, charged)
        assert abs(record["net"]-predicted) < record["radius"] < .00015
    if charged:
        prices, value = delivery.detour(root)
        np.testing.assert_array_equal(prices, LENGTH[root]/2+1.5*(np.arange(12) != root))
        assert value > 2
        assert bank.size == 3570
        released = reflection.release(bank, 1)
        assert .95 < released["spread"] < .98
        assert .51 < released["reflected"] < .54
        assert np.all(np.array(reflection.moving(bank)) > .36)


def test_reflections_at_every_wall():
    bank = reflection.build(1.5)
    assert bank.size == 11698
    assert np.all(np.array(reflection.moving(bank)) > .59)
    a, b = bank.left, bank.right
    flips = bank.sign[a] != bank.sign[b]
    assert flips.sum() == 192180
    np.testing.assert_array_equal(bank.key[a[flips]], bank.key[b[flips]])
    delta = bank.coordinates()[a[~flips]]-bank.coordinates()[b[~flips]]
    np.testing.assert_allclose(np.linalg.norm(delta, axis=1), 1.)
    # Compare a complete sparse evolution with the predicted twelve-port motion.
    initial = bank.lift(np.eye(12)[bank.root])
    evolved = expm_multiply(-.5j*bank.h, initial)
    expected = motion.expm(-.5j*motion.generator(np.zeros(6)))[:, bank.root]
    np.testing.assert_allclose(evolved, bank.lift(expected), atol=1e-12)


def test_full_field_separation():
    assert 2.90 < uncorrected.bound(False) < 3.0
    assert 3.1955 < uncorrected.bound(True) < 3.20
    for root in motion.ROOTS:
        small = uncorrected.trial(root, 4)
        large = uncorrected.trial(root, 7)
        assert small["states"] == 426 and large["states"] == 24128
        assert 7.03 < large["upper"] < 7.04 < small["upper"]
        assert delivery.detour(root)[1] < uncorrected.bound(False)


def test_joint_distance_witnesses():
    pin, (base, other) = ruler.anchors()
    assert pin == "28959fa3d6a335108fa468ef0ede83f97ef386cd9828403a764b646a7b8facfa"
    ratio, metric, weights, high = ruler.distortion(base)
    assert 569*ratio == 981
    assert metric.det() > 0
    assert [569*w for w in weights+high] == [432, 396, 45, 108, 45, 224, 300]
    assert ruler.flat(other).rank() == 2


def test_extra_ranging_contract():
    # Separate synthetic euclidean readings, including skew and fractional interpolation.
    for twice in (8, 39, 3348):
        basis = np.array([[2, 1, 0], [1, 2, 1], [1, -1, 2]])
        # Four times the coordinates in the basis of the three near displacements.
        points = np.array([[0, 0, 0], [4, 0, 0], [0, 4, 0], [0, 0, 4],
                           [6, twice, 8], [6, twice, 4], [6, twice+4, 12]]) @ basis
        data = {(i, j): int(sum((points[i]-points[j])**2)) for i, j in ruler.PAIRS}
        supplied = {p: data[p] for p in ruler.INPUTS}
        width, radius, predicted = ruler.forecast(supplied)
        assert 2*width == twice and radius == 0
        assert len(predicted) == 13 and predicted == {p: data[p] for p in predicted}
        supplied[0, 4] += 1
        supplied[2, 4] += 1
        with pytest.raises(ValueError, match="Range sum"):
            ruler.forecast(supplied)
        supplied[2, 4] -= 2
        width, radius, _ = ruler.forecast(supplied, 1)
        assert abs(2*width-twice) <= 2*radius
        with pytest.raises(ValueError):
            ruler.forecast(data)
