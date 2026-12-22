"""Independent reach checks, geometry bounds and altered sign control."""

from copy import deepcopy
import json
import numpy as np
import pytest

from . import sharp, history

DATA = json.loads((sharp.HERE / "sharp.json").read_bytes())


def test_replay():
    actual = sharp.report()
    assert actual["packet"] == DATA["packet"]
    for mode, ref in DATA["witnesses"].items():
        got = actual["witnesses"][mode]
        for k in ("events", "integer_bounds", "reach"):
            assert ref[k] == got[k]
        assert got["screening_gap"] > 0
        assert got["screening_gap"] == pytest.approx(
            ref["screening_gap"], abs=1.0e-12, rel=0
        )


@pytest.mark.parametrize("mode", sharp.order.MODES)
def test_full_patches_and_reject_inverted_sign(mode):
    info, data, _ = sharp.order.packet()
    w = DATA["witnesses"][mode]
    e = w["events"]
    bad = deepcopy(e)
    bad["C"][2] *= -1
    with pytest.raises(ValueError, match="actual"):
        sharp.check(info, data, mode, bad)
    # Numerical check in the original floating chart at all vertex pairs.
    tri = sharp.order.travel.geometry.chart(info["faces"]).xyz[np.array(info["faces"])]
    dot = sharp.gram(info)
    for end in ("P", "Q"):
        h = e[end][1]
        b = e["B"][1]
        c = e["C"][1]
        for other in (b, c, h):
            direct = tri[h] @ tri[other].T
            for (i, j), value in np.ndenumerate(direct):
                a, z = dot(info["faces"][h][i], info["faces"][other][j])
                assert a / sharp.S - 1.0e-13 <= value <= z / sharp.S + 1.0e-13
        cert = w["integer_bounds"][end]
        lo = cert["lower_chord_B"] / sharp.S
        hi = cert["upper_chord_C"] / sharp.S
        assert np.linalg.norm(tri[h, :, None] - tri[b], axis=-1).min() >= lo - 1.0e-13
        assert np.linalg.norm(tri[h, :, None] - tri[c], axis=-1).max() <= hi + 1.0e-13
        assert lo > hi
        assert (
            0
            < cert["angle_gap"] / sharp.S
            <= 2 * (np.arcsin(lo / 2) - np.arcsin(hi / 2))
        )


def test_reach_by_other_legal_order():
    info, data, _ = history.pack.load()
    edges = history.pairs(info)
    _, orders = history.verify(info, data)
    graph = np.array(info["neighbors"])
    late = [late for early, late in orders]
    for mode in ("contacts", "opening"):
        row = DATA["witnesses"][mode]
        for (a, b), (earliest, latest) in row["reach"].items():
            t, h, _ = row["events"][a]
            u, j, _ = row["events"][b]
            forward = history.frontier(late, graph, edges, h, True, mode == "opening")
            backward = history.frontier(late, graph, edges, j, False, mode == "opening")
            assert forward[u, j] == latest
            assert backward[t, h] == earliest
    row = DATA["witnesses"]["versions"]
    for (a, b), (earliest, latest) in row["reach"].items():
        t, h, _ = row["events"][a]
        u, j, _ = row["events"][b]
        d = history.distance(graph, h)[j]
        assert earliest == t + d and latest == u - d
