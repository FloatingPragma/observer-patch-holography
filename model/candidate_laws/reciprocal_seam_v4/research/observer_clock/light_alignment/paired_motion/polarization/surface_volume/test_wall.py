"""Check the continuum filters against direct occupied readings."""

import numpy as np
import pytest
from scipy.linalg import eigh

from ... import survey
from ...bulk import repeat
from .. import transport
from ..path_recoil import counter
from ..rotated_chart import chart
from . import continuum, mirror, slab, survey_wall, wall


@pytest.fixture(scope="module")
def setup():
    data = survey.recover()
    pattern, _ = repeat.recover(data, False)
    mass = 3*continuum.calibration()["fit"]["chi"]
    return data, pattern, mass


def close(x, y, tol=1e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def independent(q, x, m):
    unit = np.eye(len(q))
    h = np.block([[-m*unit, q.conj().T], [q, m*unit]])
    e, frame = eigh(h)
    weight = abs(frame[len(q):, e > 0].conj().T @ x)**2
    z = np.exp(-1j*continuum.STOP*e[e > 0]) @ weight
    return weight.sum(axis=0), np.column_stack((z.real, z.imag))


def test_opposite_tags_on_slab(setup):
    _, pattern, m = setup
    for use_counter in (False, True):
        pitch = np.array([wall.PITCH, 0.])
        q = slab.tilted(pattern, slab.PERIOD, pitch, counter=use_counter)
        _, x = wall.packet(slab.PERIOD, 1)
        accepted, phases = independent(q, x, m)
        result = wall.read(pattern, 1, m, use_counter)
        close(result["accepted"], accepted)
        close(result["quadratures"], phases)
        # Reversing the pitch exchanges the two spin readings.
        reverse = slab.tilted(pattern, slab.PERIOD, -pitch, counter=use_counter)
        _, other = independent(reverse, x, m)
        close(other[::-1], phases)
        if use_counter:
            close(phases[0], phases[1])
        else:
            assert .028 < result["first"][0] < .029
            assert np.min(result["fractions"]) < .006
            assert np.max(result["fractions"]) > .989
            assert phases[0, 0]-phases[1, 0] > .74


def test_wall_limit_and_spectral_weights(setup):
    _, pattern, m = setup
    speed = pattern.moment/2
    p, depth = wall.PITCH, wall.DEPTH
    theory = wall.limit(m, speed, False)
    # Independent quadrature on half of the unfolded circle.
    points, weights = np.polynomial.legendre.leggauss(120)
    z = depth*(points+1)/2
    norm = np.sqrt(weights*depth/2)
    envelope = norm*np.exp(-p*z)
    envelope /= np.linalg.norm(envelope)
    other = norm*np.exp(p*z)
    other /= np.linalg.norm(other)
    close(theory["fractions"], [1., (other @ envelope)**2])
    close(theory["quadratures"][0], [np.cos(46*m), -np.sin(46*m)])
    q = np.pi*np.arange(1, 41)/depth
    standing = norm*(np.cos(np.outer(q, z))+(p/q)[:, None]*np.sin(np.outer(q, z)))
    standing /= np.linalg.norm(standing, axis=1)[:, None]
    close(standing @ standing.T, np.eye(len(q)))
    close(standing @ other, 0.)
    energy = np.hypot(m, speed*np.hypot(p, q))
    wave = np.r_[np.exp(-46j*m), (1+m/energy)*np.exp(-46j*energy)/2]
    fraction = np.r_[(other @ envelope)**2, (standing @ envelope)**2]
    approx = wave @ fraction
    assert abs(approx-theory["quadratures"][1] @ [1., 1j]) < 1-fraction.sum()+1e-8
    for use_counter in (False, True):
        goal = wall.limit(m, speed, use_counter)
        fine = wall.read(pattern, 2, m, use_counter)
        coarse = wall.read(pattern, 1, m, use_counter)
        for key in ("first", "quadratures"):
            target = goal["lowest" if key == "first" else key]
            assert np.linalg.norm(fine[key]-target) < np.linalg.norm(coarse[key]-target)


def test_tangential_mirror_and_finite_chart_obstruction(setup):
    data, pattern, _ = setup
    for layers in (3, 5, 16):
        for k in (np.zeros(2), np.array([.25, 0.]), np.array([-.15, .3])):
            ordinary = slab.tilted(pattern, layers, k)
            changed = mirror.folded(pattern, layers, k)
            close(changed, slab.tilted(pattern, layers, k, counter=True))
            if np.any(k):
                assert np.max(abs(changed-ordinary)) > .01
            else:
                close(changed, ordinary)
    parent = transport.build(data, False)
    centre, = np.flatnonzero(parent.reports == 5854)
    part, _ = chart.restrict(parent, centre, chart.actions(parent))
    for ports in (parent, part):
        stats = mirror.audit(ports)
        assert stats["classes"] == 16 and stats["asymmetric"] > 0
        # Try every image of each step by comparing actual displacement sets.
        sites = np.rint(data.positions*2/[np.sqrt(3), 1, 1]).astype(int)
        mask = np.isin(data.reports, ports.reports)
        edges = data.edges[mask[data.edges].all(axis=1)]
        steps = np.rint(ports.directions*2/[np.sqrt(3), 1, 1]).astype(int)
        a, b = np.vstack((edges, edges[:, ::-1])).T
        if ports is part:
            # The 299-report instrument also masks any edge whose rotated
            # images are incomplete. Recompute that filter from the raw edges.
            origin = sites[data.reports == 5854]
            pairs = np.column_stack((sites[a]-origin, sites[b]-origin))
            pairs_set = set(map(tuple, pairs))
            keep = np.ones(len(a), bool)
            for rotation in chart.GROUP:
                images = (pairs.reshape(-1, 2, 3) @ rotation.T).reshape(-1, 6)
                keep &= np.array([tuple(x) in pairs_set for x in images])
            a, b = a[keep], b[keep]
        directions = sites[b]-sites[a]
        starts = [set(map(tuple, sites[a[(directions == d).all(axis=1)]])) for d in steps]
        assert sum(map(len, starts)) == 2*stats["edges"]
        assert all(starts)
        misses = 0
        for d, group in zip(steps, starts, strict=True):
            ends = {tuple(x+d) for x in group}
            possible = [t for t, other in zip(steps, starts, strict=True) if ends == other]
            np.testing.assert_array_equal(possible, [-d])
            index, = np.flatnonzero((steps == d*[1, 1, -1]).all(axis=1))
            misses += len(ends ^ starts[index])
        assert misses == stats["asymmetric"]


def test_same_meter_on_the_registered_star(setup):
    data, _, m = setup
    ports = transport.build(data, True)
    n = len(ports.reports)
    actions = chart.actions(ports)
    centres = np.flatnonzero((ports.targets[:n] < n).all(axis=1))
    first = next(i for i in centres if len(chart.component(ports, int(i), actions)[0]) == 17)
    star, _ = chart.restrict(ports, int(first), actions)
    x = survey_wall.probe(star, wall.PITCH)
    result = survey_wall.compare(star)
    for endpoint, key in ((False, "counter"), (True, "tangent")):
        q = counter.coupled(star, np.array([wall.PITCH, 0., 0.]), endpoint=endpoint)
        accepted, phases = independent(q.toarray(), x, m)
        close(accepted, result[key]["accepted"])
        close(phases, result[key]["quadratures"])
        if endpoint:
            u, s, _ = np.linalg.svd(q.toarray())
            close(np.linalg.norm(u[:, s < 1e-10].conj().T @ x, axis=0)**2, result[key]["rest"])
