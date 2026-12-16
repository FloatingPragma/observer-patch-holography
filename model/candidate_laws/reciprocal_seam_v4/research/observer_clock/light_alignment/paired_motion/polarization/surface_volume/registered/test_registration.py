"""Tests of the address refinement, all retained cuts and charged kernel."""

from itertools import product

import numpy as np
import pytest
from scipy.sparse.linalg import expm_multiply

from .... import survey
from ....bulk import repeat
from ... import transport
from ..matching import bands
from . import crossing, finite, observe, predict, residual, sites, turns


@pytest.fixture(scope="module")
def bank():
    data = survey.recover()
    pattern, _ = repeat.recover(data, False)
    return data, pattern


def test_carries_independently(bank):
    _, pattern = bank
    for L in range(1, 6):
        n = L**3
        offsets = sites.digits(L)
        origin = sites.origin(L)
        p = sites.anchors(L, origin)
        assert np.all((p @ bands.partner(L)) % n == origin)
        assert len(np.unique(p[:, [0, 2]], axis=0)) == n*n
        assert np.all(np.max(abs(offsets), axis=0) <= L)
        if L <= 3:
            all_sites = (p[:, None]+offsets) % n
            assert np.unique(all_sites.reshape(-1, 3), axis=0).shape == (n**3, 3)
        seen = set()
        for step in pattern.directions:
            _, shifts = sites.moves(L, step, offsets)
            for shift in np.unique(shifts, axis=0):
                if tuple(shift) in seen:
                    continue
                seen.add(tuple(shift))
                codes, numbers = np.unique((p+shift)//n, axis=0, return_counts=True)
                brute = {tuple(key): value for key, value in zip(codes, numbers, strict=True)
                         if np.any(key)}
                assert sites.carries(L, shift, origin) == brute


def test_missing_directions_and_coarse_control(bank):
    data, pattern = bank
    routes = sites.traffic(data, True)
    size = len(data.reports)
    assert sum(routes.values()) == 112916
    for L in (1, 2, 3, 4, 5, 6, 9):
        old = sites.cuts(L, pattern.directions, routes, size, 0)[1]
        new = sites.cuts(L, pattern.directions, routes, size, sites.origin(L))[1]
        assert new["covered"] == 16 and new["least_per_leg"] >= 1
        if L == 1:
            assert new == old and new["misses"] == 75532
        else:
            assert old["covered"] == 12


def test_periodic_column_against_finite_operator(bank):
    _, pattern = bank
    m = 1/36
    for L in (1, 2):
        n = L**3
        pair, residue = finite.pair_bank(pattern, 0, L, True)
        h = finite.generator(pair, residue, False)
        state = residual.rest(pattern, L, m)
        a, b = state["rail"]
        corr = state["correction"][residue]
        x, y = 1+corr[:, 0], corr[:, 1]
        up = np.array([1., 0.])
        wave = []
        for f in pair.frames:
            field = np.einsum("ni,iab,b->na", corr[:, 2:]*f, transport.AXES, up)
            low = (a*x+b*y)[:, None]*up-b*field
            high = (b*x+a*y)[:, None]*up+a*field
            wave.append([low, high])
        vector = np.array(wave).transpose(1, 3, 0, 2).ravel()
        assert abs(np.linalg.norm(vector)**2*state["retained"]/pair.size-1) < 1e-12
        diff = np.linalg.norm(n*(h @ vector)-state["energy"]*vector)/np.linalg.norm(vector)
        traffic = {(1, 0, 0): 1, (-1, 0, 0): 1}
        missed, census = sites.cuts(L, pattern.directions, traffic, 2, sites.origin(L))
        assert pair.census()["missed"] == 8*census["misses"]
        assert diff <= residual.errors(pattern, L, missed, state)+1e-12


def test_two_finite_replays(bank):
    _, pattern = bank
    for grouped, active in product((False, True), repeat=2):
        pair, residue = finite.pair_bank(pattern, 1, 2, grouped, active)
        raw = finite.generator(pair, residue, False)
        reduced = finite.generator(pair, residue, True)
        probes = []
        for side in range(2):
            mask = np.arange(len(residue))//512 == side
            probes.append(mask/np.linalg.norm(mask))
        x, y = [finite.inputs(pair, mask, False) for mask in probes]
        exact = np.vdot(y, expm_multiply(-6j*raw, x))
        answer = finite.transfer(reduced, pattern.rate.sum()+1/36,
                                 *(finite.inputs(pair, mask, True) for mask in probes), 6)
        np.testing.assert_allclose(answer, [exact.real, exact.imag], rtol=0, atol=1e-12)
        assert (abs(exact) > 1e-4) == active


def test_three_normals_and_massless_limit(bank):
    data, _ = bank
    faces = crossing.faces(data, False)
    assert abs(np.linalg.det([face["normal"] for face in faces])) > .8
    for i, face in enumerate(faces):
        for terms in (np.zeros(2), np.array([.032, -.01]), np.array([-.006, .004])):
            full = observe.propagate(i, face["normal"], terms)
            np.testing.assert_allclose(crossing.signal(i, terms), full, rtol=0, atol=2e-10)
    np.testing.assert_allclose(predict.neutral(0)[:, 0], [.032, 0., .032], atol=1e-14)
    assert abs(predict.neutral(0)[1, 1]-.016) < 1e-14


def test_held_comparisons():
    for result in observe.run()["homes"].values():
        lo, hi = result["fit"]["magnitude"]
        assert lo < .027749072 < hi < 1/36
        for axis, row in enumerate(result["tests"]):
            trial = row["trial"]
            assert min(trial["margin"]) > 0
            assert row["cut_error"] <= 2*crossing.PAD
            if axis:
                assert min(trial["imaginary_margin"]) > 0
                for other in ("uniform_cost_imaginary", "neutral_imaginary"):
                    assert abs(row[other][1]-trial["observed_imaginary"][1]) > 1e-5


def test_refuse_unresolved_and_overpriced():
    with pytest.raises(ValueError, match="Unresolved"):
        predict.infer(np.zeros((2, 2)))
    with pytest.raises(ValueError, match="range"):
        predict.infer(np.array([[0, crossing.SHOTS]]*2))
    with pytest.raises(ValueError, match="counts"):
        crossing.contrast(np.array([-1, 3]))


def test_order_constraint_from_counts(bank):
    data, _ = bank
    normals = [row["normal"] for row in crossing.faces(data, False)]
    for row in turns.run()["homes"].values():
        hits = row["counts"]
        g, e = turns.decode(normals, hits)
        assert row["gap"] > 1.99
        assert row["common_exit_upper"] < 2.4e-6
        # Build columns by acting with commutators on the matrix units.
        columns = [np.stack([a @ z-z @ a for a in g]).ravel()
                   for z in np.eye(16).reshape(16, 4, 4)]
        singular = np.linalg.svd(np.column_stack(columns), compute_uv=False)
        assert abs(singular[-2]-row["gap"]) < 1e-12
        with pytest.raises(ValueError, match="rotation channel"):
            turns.decode(normals, np.zeros_like(hits))
        with pytest.raises(ValueError, match="commutant"):
            turns.gap(np.array([np.eye(4), np.diag([1, 1, -1, -1])]))
        with pytest.raises(ValueError, match="witness"):
            turns.bounded_order(g[[1, 0, 2, 3]], e)


def test_survey_residual():
    rows = residual.run()["sizes"]
    assert rows[1]["defect"] == 0
    assert rows[1]["misses"] == 75532
    assert all(r["covered"] == 16 for r in rows.values())
    assert rows[49]["defect"] < .005585
    assert rows[49]["retained"] > .99999997
    assert np.all(np.diff([r["defect"] for n, r in rows.items() if n > 1]) < 0)
