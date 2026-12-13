"""Audit the local write, the independent terminal reader and the field minimum."""

import json
from math import cos, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from . import opening as m

DATA = json.loads(Path(m.__file__).with_name("opening.json").read_bytes())


def contains(ab, x):
    assert ab[0] <= x <= ab[1]


def test_local_source_and_rejections():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    assert [r["field"] for r in DATA["panels"]] == [-1, -2, 0, -3]
    for run in DATA["panels"]:
        for key in m.QUESTIONS:
            contains(m.bounds(m.interval(run["counts"][key])), run["rates"][key])
        marked = run["marked"]
        assert abs(marked["right"]-.5) < 1e-14
        assert abs(marked["rest1"]-1/90) < 1e-14
        assert abs(marked["out"]-run["rates"]["out"]) < 1e-14
        assert run["half_exchange"]["out"] < .147 < .49 < run["rates"]["out"]
        with pytest.raises(ValueError, match="charge response"):
            m.local(m.interval(m.TRIALS//2), m.interval(run["counts"]["out"]))
        with pytest.raises(ValueError, match="terminal"):
            m.decode(dict(run["counts"], rest2=round(marked["rest2"]*m.TRIALS)))
        with pytest.raises(ValueError, match="transfer"):
            m.terminal(m.interval(run["counts"]["rest1"]), m.interval(10000), m.interval(60000))
        with pytest.raises(ValueError, match="count"):
            m.decode(dict(run["counts"], turn2=-1))


def test_two_turns_on_the_odd_ray_and_the_independent_scale():
    source = np.array([1., -1.])/sqrt(2)
    for run in DATA["panels"]:
        f = run["field"]
        g = pi/4
        d = (2*f+3)/72
        w = hypot(g, d)
        b = cos(w) + 1j*d*sin(w)/w
        t = 1j*g*sin(w)/w
        a = np.array([[b, t], [t, b.conjugate()]])
        contains(run["measured"]["charge"]["detuning_over_exchange"], d/g)
        contains(run["measured"]["even"]["transfer"], abs(t)**2)
        for k, port in [(0., "rest"), (pi/2, "turn")]:
            z = -np.exp(1j*k)
            u = np.array([[b, t/z], [t*z, b.conjugate()]]) @ a
            for n in (1, 2):
                v = np.linalg.matrix_power(u, n) @ source
                expect = abs(v.sum())**2/90
                assert abs(run["rates"][port+str(n)]-expect) < 2e-14
            if k == 0:
                angles, rays = np.linalg.eig(u)
                np.testing.assert_allclose(abs(rays.conj().T @ source)**2, .5,
                                           atol=2e-14, rtol=0)
                delta = abs(np.angle(angles[0]))
                contains(run["measured"]["even"]["half_gap"], delta)
                for key in ("charge", "even"):
                    contains(run["measured"][key]["inertia"], sin(delta)/abs(t)**2)


def test_field_minimum_and_first_departure():
    # The polynomial certificate handles the infinite tail. Bound the
    # exceptional cases without using the sampled frequency or charge counts.
    iv = m.iv
    g = iv.pi/4
    first = 1/(72*g)
    assert 6*first > .106
    for run in DATA["panels"]:
        r = (2*run["field"]+3)*first
        w = g*iv.sqrt(1+r**2)
        p = (g*iv.sin(w)/w)**2
        mass = 2*abs(r)*iv.sqrt(1/p-r**2)
        if run["field"] in (-1, -2):
            assert .05001534 < mass < .05001535
        else:
            assert .14999245 < mass < .14999247
        for key in ("charge", "even"):
            lo, hi = run["measured"][key]["inertia"]
            assert lo < mass < hi


def test_summing_over_the_upper_is_different_from_erasing_its_rank():
    links = m.waves.wiring(False)
    for run in DATA["panels"]:
        f = run["field"]
        s, order, _, _ = m.neutral_clock.sectors(links, f)
        v = np.zeros(90, complex)
        v[order.ravel()] = m.source(s, order, f)
        z = s.evolve(2, v)[order].reshape(5, 2, 9)
        even = ((-1.)**np.arange(5)) @ z.sum(axis=1)
        ignored = np.linalg.norm(even)**2/10
        assert abs(ignored - run["rates"]["rest1"]) > .01
