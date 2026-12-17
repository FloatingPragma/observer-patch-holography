"""Independent checks of the native, actively commanded trit comparison."""

import json
from itertools import combinations_with_replacement

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import Sector
from . import native_echo as n
from .test_motion import same, saved


def test_archive_and_raw_counts():
    r = n.make()
    same(json.loads(json.dumps(r)), saved("native_echo"))
    assert r["probability_failure"] + r["one_bit_failure"] < 0.00295
    assert r["means"] == 3696 and r["history_means"] == 1536
    assert r["signal"]["first"] == [[0, 2, 2, 5, 8], [6, 3, 3, 3, 0]]
    assert r["signal"]["unaveraged_change"] > 0.16
    assert r["min_signed_reference"] > 0.087
    for home in n.PANEL:
        assert r["one_bit"][home]["outside_lower"] > 0.16737
        z = r["trials"]["birth"]["readings"][home]
        assert z["other_scalar_replay"]["raw_range_residual"] < 0.00035
        assert z["calibrated"]["triples"] == 2912
        assert z["calibrated"]["centre_rank"] == 2
        assert z["motion"]["speed_bounds"][0][0][0] > 0.3116
        assert z["first_centre_range"] < 0.001 and z["first_vertical_range"] > 0.802


def test_every_exchange_block_on_the_registered_generator():
    w, _, _, gates = n.full()
    ix = {tuple(row): j for j, row in enumerate(w)}
    source, _ = n.motion.born.archive()
    ids = source["guide"]
    s = n.motion.apparatus()[0]
    visited = []
    for a, b, c in combinations_with_replacement([1, 2, 3], 3):
        sector = Sector(
            s.edges, dict(zip(ids, [a, 4, 5, b, c], strict=True)), s.fluxes[0]
        )
        assert sector.exterior == (0,) * 5
        j = [
            ix[tuple(row[sector.owners.index(k)] for k in ids)] for row in sector.words
        ]
        visited.extend(j)
        for layer, op in zip(sector.layers, gates, strict=True):
            ideal = expm(-1j * sector._generator(layer))
            np.testing.assert_allclose(
                op.toarray()[np.ix_(j, j)], ideal, atol=2e-13, rtol=0
            )
    assert sorted(visited) == list(range(540))


def test_rotations_and_unconditional_feedback():
    # Rotate the initial trits explicitly on a separate copy.
    # Weak marks and orthogonal colour clicks remain in the sample.
    axes = n.AXES
    np.testing.assert_allclose(axes[n.OPP], axes.conj(), atol=1e-13)
    for perm, _, u in n.charts.lifts():
        q = u[:3, :3]
        np.testing.assert_allclose(q @ axes @ q.conj().T, axes[list(perm)], atol=1e-13)
    _, loc, z, ops = n.full()
    perm, _, u = list(n.charts.lifts())[34]
    rotated = z.copy()
    for k in (0, 3, 4):
        rotated[loc[k]] = u[:3, :3] @ rotated[loc[k]]

    def output(x):
        for op in ops:
            x = op @ x
        y = n.command(x, loc)
        p = n.receiver(y, loc[4])
        for j in range(4):
            np.testing.assert_allclose(
                p[j], np.repeat(p[j, :1], 12, axis=0), atol=1e-13
            )
        for op in ops * 3:
            y = op @ y
        return n.receiver(y, loc[4])

    np.testing.assert_allclose(
        output(rotated)[:, perm][:, :, perm], output(z), atol=1e-13, rtol=0
    )


@pytest.mark.parametrize("home", n.PANEL)
def test_receiver_cannot_read_registration(home):
    r = saved("native_echo")
    err = r["vector_error"]
    for guide in r["trials"].values():
        z = guide["readings"][home]
        tape = np.asarray(z["samples"])
        assert np.all(tape.sum(axis=-1) == n.N)
        X = n.vectors(tape)
        ix, chain, _ = n.identify(X[::-1, ::-1], home, err)
        np.testing.assert_array_equal(ix, guide["case_keys"][home][::-1])
        with pytest.raises(ValueError):
            n.identify(np.repeat(X.mean(1)[:, None], 2, axis=1), home, err)
        with pytest.raises(ValueError):
            n.identify(np.concatenate([X[:9], X[:1]]), home, err)
        with pytest.raises(ValueError):
            n.resolve(chain * 0.927, err, False)


def test_width_is_distinguishable_but_its_scale_needs_a_comparison():
    z = saved("native_echo")["trials"]["birth"]["readings"]["A"]
    d = np.array(z["calibrated"]["steps"])
    p = np.vstack([np.zeros(12), d.cumsum(axis=0)])
    x = n.bearings(p[np.array(n.motion.born.SITES)])
    np.testing.assert_allclose(x[4, :-1], x[2, :-1], atol=1e-12)
    assert x[2, -1] - x[4, -1] > 0.8027
    for scale, want in [(0, 2), (0.25, 3), (1, 3), (7, 3)]:
        y = x.copy()
        y[:, -1] *= scale
        w, v = y[np.array(n.motion.JOINT)[n.motion.WITNESS]].transpose(1, 0, 2)
        for path in [w, v, w - v]:
            assert np.linalg.matrix_rank(path - path[0], tol=1e-10) == want


def test_history_from_private_clock_marks_and_fresh_counts():
    r = saved("native_echo")
    err = r["vector_error"]
    for name, row in r["histories"].items():
        left, right = [row["receivers"][h] for h in n.PANEL]
        assert left["matched"] == right["matched"]
        if name == "unselected":
            assert left["matched"] == ["BC/AD", "AC/BD", "AB/CD", "AD/BC"]
        else:
            assert left["matched"] == [n.motion.name(i) for i in n.motion.WITNESS]
        for h, end in zip(n.PANEL, [left, right], strict=True):
            steps = r["trials"]["birth"]["readings"][h]["calibrated"]["steps"]
            assert list(end["data"]["batches"]) != end["ordered_tags"]
            assert end["ranks"] == [3, 3, 3]
            assert end["largest_endpoint_residual"] < 0.00043
            v = end["data"]
            v["batches"] = dict(reversed(v["batches"].items()))
            test = n.follow(h, v, steps, err)
            assert test["matched"] == end["matched"]
        # The two clock intervals must overlap at the same placement.
        assert row["agreement"]["separate_midpoint_velocity_difference"] < 0.00049
        stamps = left["data"]["batches"]
        a, b = left["ordered_tags"][1:3]
        stamps[a], stamps[b] = stamps[b], stamps[a]
        lost = n.follow(
            "A",
            left["data"],
            r["trials"]["birth"]["readings"]["A"]["calibrated"]["steps"],
            err,
        )
        with pytest.raises(ValueError, match="Unmatched"):
            n.compare(lost, right)
        late = right["data"]["phase"]["records"]
        a, b = right["ordered_tags"][1:3]
        late[a] = late[b]
        with pytest.raises(ValueError, match="overlap"):
            n.follow("E", right["data"], steps, err)


def test_projection_cover_by_separate_centre_coordinates():
    # Ignore the integer implementation and the inferred port words.
    s, _, y, z = n.motion.apparatus()
    paths, p = n.motion.monitored(n.motion.unitary(s), y, z, [1] * 3)
    points = n.motion.sites()[:, :, :2]
    w, v = points[:2, paths]
    ok = np.any(paths == n.motion.SWAP, axis=1)
    for g in (w, v, w - v):
        ok &= np.linalg.svd(np.diff(g, axis=1), compute_uv=False)[:, 1] > 1e-8
    q = saved("native_echo")["projection_cover"]
    assert ok.sum() == q["all_three_paths"] == 19
    assert abs(float(p[ok].sum()) - q["probability"]) < 1e-12
