"""Check the sparse calculation against independent solves and full reflection dynamics."""

from types import SimpleNamespace

import numpy as np
import pytest

from ..bulk import repeat
from . import experiment, field, read, recoil, walk


def fixture():
    sites = [(0, 0, 0)]
    sites += [(0, i, j) for i in range(-1, 2) for j in range(-1, 2) if i or j]
    sites += [(s, -s*a, -s*b) for s in (-1, 1) for a in (0, 1) for b in (0, 1)]
    x = np.array(sites) @ repeat.BASIS
    edges = [(i, j) for i, j in zip(*np.triu_indices(len(x), 1))
             if tuple(np.subtract(sites[i], sites[j])) in sites]
    i, j = np.array(edges).T
    return SimpleNamespace(positions=x, optics=x, reports=np.arange(len(x)),
                           edges=np.array(edges), arrival=.25,
                           count=np.where(np.linalg.norm(x[i]-x[j], axis=1) < .9, 1, 2))


@pytest.mark.parametrize("multiplicity", (1, 3))
def test_electric(multiplicity):
    data = fixture()
    model = field.recover(data, False, multiplicity)
    control = field.recover(data, True, multiplicity)
    lap = model.lap.toarray()
    g = np.linalg.pinv(lap, hermitian=True)*model.cost
    i, j = data.edges.T
    np.testing.assert_allclose(model.dipoles, g[i, i]+g[j, j]-2*g[i, j], atol=1e-14)
    np.testing.assert_allclose(model.dipoles, control.dipoles, atol=1e-14)
    np.testing.assert_allclose(model.prices["booking"], g.diagonal(), atol=1e-14)
    for p in (model.flat, np.arange(len(g))/sum(range(len(g)))):
        row = g.diagonal()-2*g @ p+p @ g @ p
        np.testing.assert_allclose(lap @ row, 2*model.cost*(model.flat-p), atol=1e-14)
    with pytest.raises(ValueError):
        field.selected(model.lap, np.arange(len(g)), data.edges)


def test_reflection_and_voltage():
    data = fixture()
    f = field.recover(data, True).prices["booking"]
    clock = walk.Clock(data, f)
    s = clock.matrix.toarray()
    lam, u = np.linalg.eigh(s)
    prices = np.arcsin(np.sqrt(lam))
    h = (u*prices) @ u.conj().T
    assert np.min(np.linalg.eigvalsh(h-np.diag(clock.price))) > -1e-13
    ports = clock.outputs()
    np.testing.assert_allclose((ports.conj().T @ ports).toarray(), s, rtol=0, atol=1e-14)
    np.testing.assert_allclose(walk.voltage(clock, ports, u[:, 0])["work"],
                               prices[0], rtol=0, atol=1e-12)
    # A full isometric dilation, iterated without projecting out failed flags.
    a = np.vstack([ports.toarray(), (u*np.sqrt(1-lam)) @ u.conj().T])
    v = np.ones(len(s), complex)/np.sqrt(len(s))
    v[1] *= 1j
    with pytest.raises(ValueError):
        walk.voltage(clock, ports, v)
    out = a @ v
    for step, expected in walk.reflect(ports, v, range(1, 33)).items():
        out[:ports.shape[0]] *= -1
        out = 2*a @ (a.conj().T @ out)-out
        w = a.conj().T @ out
        np.testing.assert_allclose(walk.norm(out), 1., atol=1e-12)
        np.testing.assert_allclose([abs(v.conj() @ w)**2, 1-walk.norm(w)],
                                   [expected["start"], expected["outside"]], atol=1e-12)
    # Direct energy curvature, using all modes, must obey the masked upper bound.
    v = u[:, 0]
    for x in data.positions.T:
        mask = np.tile(x, 2)*v
        size = walk.norm(mask)
        prob = np.vdot(mask, s @ mask).real/size
        true = 2*np.vdot(mask, h @ mask-prices[0]*mask).real
        assert true <= 2*size*(np.arcsin(np.sqrt(prob))-prices[0])+1e-12


def test_probability_edges():
    assert recoil.band(0)[0] == pytest.approx(0.)
    assert recoil.band(read.N)[1] == 1.
    assert read.forecast([0., .5], 16) == [0., 1.]
    with pytest.raises(ValueError):
        read.credit(.1, .2, [.2, .3])


def test_registered_moves():
    result = experiment.run()
    assert set(result["homes"]) == {1597151118, 1597151106}
    for model, first in (("field", 865), ("changed", 909)):
        e = result[model]
        assert e["local"]["by_radius"] == [0, first, 933-first]
        assert e["local"]["minimum"] > 0
        assert e["obstruction"]["negative_full"] == 933
        assert e["prices"]["signed"][0] > 6.
        lower, marker = e["rows"]
        assert (lower["moves"], marker["moves"]) == (9014, 8304)
        assert lower["writes"] == [3, 3] and marker["writes"] == [0, 0]
        assert marker["v4"] == 0 < marker["minimum"]
        assert lower["v4"] > lower["paired"]
    assert .02319 < result["path"]["line"]["price"] < .02320
    assert .03207 < result["one"]["line"]["price"] < .03208
    for home in result["homes"].values():
        assert .02321 < home["line"]["price"] < .02322
        assert .02005 < home["work"]["field"] < .02007
        assert .00315 < home["work"]["motion"] < .00316
        assert home["spin"]["reversed"] > .98
        assert min(home["spin"]["rank"]) > .000004
        assert max(axis["upper"] for axis in home["recoil"]["axes"]) < .94
    for row in [*result["homes"].values(), result["one"]]:
        assert max(axis["upper"] for axis in row["recoil"]["axes"][1:]) < .90
        observed = row["record"]
        assert observed["compatible"] and observed["mixed_ok"]
        assert all(v["agrees"] for v in observed["returns"].values())
        flags = row["purchase"]["flags"]
        assert flags["low_ordinary"] == flags["high_more"] == [0., None]
        assert flags["high_ordinary"] == flags["high_opposite"] == [1., 1.]
        for test in row["exchange"].values():
            assert test["law"]["scores"][0] > .99
            assert test["law"]["scores"][1] < .01
            records = test["records"]
            same, opposed = records["trials"]
            assert records["parked"] > opposed["interval"][1]
            assert same["interval"][0] > 0 > records["bypass"]
            assert sum(opposed["counts"]) == read.N
