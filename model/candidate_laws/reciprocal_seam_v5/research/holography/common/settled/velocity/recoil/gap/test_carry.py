"""Cross-check clock transport, the spectator control and the receiver rank."""

from copy import deepcopy
from functools import cache
import json
import os

import numpy as np
import pytest
from scipy.linalg import expm

from ......seeded_replay import check_draws
from .. import line
from . import carry, moving as m, pair, series, source, two_clocks as t


@cache
def saved():
    return json.loads(m.OUTPUT.read_bytes()), json.loads(series.OUTPUT.read_bytes())


def test_independent_replays():
    root = os.environ.get("OPH_LDC_ROOT")
    data, span = saved()
    check_draws(data, m.run(root), "db5b6fd37852dc4661e02d27f072583c2a52cf735db57c5bc02bf76d677163d9")
    assert series.run(root) == span
    base = source.prepare()
    for name in source.SIZES:
        p = data["launch"][name]
        assert p["probability"] == pytest.approx(base[name+"0"]["success"]/2, abs=1e-10)
        assert np.prod(p["conditional"]) == pytest.approx(p["probability"], abs=1e-10)


def test_full_sector():
    # Build all 56 joint words, without using the factorization. The other
    # orientation of the first edge also changes its electric reading.
    for mode in ("vacancy", "doublet", "balanced"):
        exp = pair.hardware("world", 8, mode=mode)
        mark, other = pair.material("world", 8, mode)
        edges = [(i, i+1) for i in mark["order"]]
        sector = line.v.dynamics.Sector(edges, dict(enumerate([5, other]+[mark["background"]]*6)),
                                        [mark["initial"][i] for i in mark["order"]])
        ix = np.array([8*w.index(5)+w.index(other) for w in sector.words])
        assert len(np.unique(ix)) == 56
        for group, turn in zip(sector.layers, exp.turns, strict=True):
            actual = expm(-1j*sector._generator(group))
            np.testing.assert_allclose(turn.toarray()[np.ix_(ix, ix)], actual, atol=1e-13, rtol=0)
        if mode == "vacancy":
            reference = exp
        elif mode == "doublet":
            for u, v in zip(exp.turns, reference.turns, strict=True):
                np.testing.assert_array_equal(u.toarray(), v.toarray())


def test_equal_price_exterior_power():
    # In the alternating order sector a balanced pair of unlike marks is
    # exactly the determinant of two independent one-body propagators.
    data, _ = saved()
    for name, sizes in source.SIZES.items():
        n = sizes[-1]
        exp = pair.hardware(name, n, mode="balanced")
        for (l, wave, block, x, y), (t0, a, b) in zip(
                exp.evolve(t.STOPS), data["equal"][name], strict=True):
            assert l == t0
            wedge = np.outer(x, y)-np.outer(y, x)
            np.testing.assert_allclose(wave[:, :, 0]-wave[:, :, 1], wedge, rtol=0, atol=3e-12)
            np.testing.assert_allclose(wave[:, :, 0].T, wave[:, :, 1], rtol=0, atol=3e-12)
            expected = np.sum(abs(block[n//2:, :, 0])**2)
            assert max(abs(p/m.TRIALS-expected) for p in (a, b)) < carry.resolution(m.TRIALS)
        # A change in the charge price breaks this calculation.
        _, wave, _, x, y = next(pair.hardware(name, n).evolve([7]))
        assert np.linalg.norm(wave[:, :, 0]-wave[:, :, 1]-np.outer(x, y)+np.outer(y, x)) > .01


def test_arrival_and_coherence():
    data, _ = saved()
    for name, sizes in source.SIZES.items():
        for n in sizes:
            label = name+str(n)
            site, stop = m.RECEIVER[label]
            order = source.entry(name, n)["order"]
            arm = data["arms"][label]
            results = carry.decode(arm, site, stop, order)
            exp = pair.hardware(name, n)
            for l, _, blocks, _, _ in exp.evolve(t.STOPS):
                row = results[l]
                far = blocks[n//2:]
                s = np.linalg.svd(far, compute_uv=False)**2
                whole = np.linalg.svd(far.reshape(-1, 2), compute_uv=False)**2
                assert np.max(abs(row["pooled"]-whole[::-1])) < row["error"] < 5e-7
                assert np.max(abs(row["assisted"]-s[:, 1])) < row["error"]
                assert row["by_bond"] <= row["pooled"][0]+n*row["error"]
                if l == stop:
                    peak = blocks[site]
                    coherent, error = row["open"]
                    assert abs(coherent+abs(np.linalg.det(peak))) < error < 2.7e-6
                    assert coherent+error < -.0026
                    value, width = row["copied"]
                    assert abs(value) < width
                    assert row["assisted"][site-n//2] > .002
            if n == 80:
                assert results[79]["sharp"] > 3*results[79]["chance"]
                assert results[128]["sharp"] > 29*results[128]["chance"]
                assert results[128]["pooled"][0] < .0035
                assert results[128]["pooled"][1] > .187


def test_autonomous_rank():
    _, series_data = saved()
    for name, sizes in source.SIZES.items():
        for n in sizes:
            label = name+str(n)
            readings = series_data["arms"][label]
            travel, parked = series.check(label, readings, source.entry(name, n)["order"])
            assert travel["rank"] == 16 and parked["rank"] == 3
            assert travel["least"] > 8e-7 and travel["distance"] > .045
            assert parked["third"] > 3 and parked["fourth"] < parked["error"]
            # Independent check on the column span of the ideal coherent
            # maps. Two fixed encodings of one phase give at most rank two.
            site, stop = m.RECEIVER[label]
            exp = pair.hardware(name, n)
            windows = range(stop, stop+series.SIZE)
            maps = np.array([blocks[site].T.ravel() for _, _, blocks, _, _ in exp.evolve(windows)])
            assert np.linalg.svd(maps, compute_uv=False)[-1] > .007


def test_controls_catch_bad_records():
    data, panels = saved()
    arm = deepcopy(data["arms"]["world12"])
    order = source.entry("world", 12)["order"]
    arm["detector"]["open"][5][5] = m.TRIALS
    with pytest.raises(ValueError, match="port"):
        carry.decode(arm, *m.RECEIVER["world12"], order)
    rows = deepcopy(panels["arms"]["world12"])
    rows["answers"][0] = rows["answers"][1]
    with pytest.raises(ValueError, match="window"):
        series.check("world12", rows, order)
    # A clock with arbitrary random delays at every stop and a scalar
    # attenuation still has rank at most three.
    rng = np.random.default_rng(42)
    phases = rng.uniform(size=(25, 4))*6
    attenuated = rng.uniform(size=(25, 1))*.6
    mixed = np.mean(.5+.4*np.cos(phases[:, :, None]+np.arange(16)), axis=1)
    mock = np.rint(mixed*attenuated*series.TRIALS).astype(np.int64)
    assert series.rank(mock)["rank"] == 3
    with pytest.raises(ValueError, match="Integer inverse"):
        series.certify_full(mock)
