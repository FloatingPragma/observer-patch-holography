"""Independently discriminate a common band centre from a chamber work reading."""

from fractions import Fraction as F
import numpy as np
from numpy.testing import assert_allclose as close
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import empty_arm as e


def test_connections_are_acyclic_and_each_release_has_its_own_cuts():
    edges, closed = e.connection()
    graph = {}
    for i, j in edges:
        graph.setdefault(i, set()).add(j)
        graph.setdefault(j, set()).add(i)
    reached = {10}
    for _ in graph:
        reached.update(*(graph[i] for i in tuple(reached)))
    assert reached == graph.keys()
    assert len(edges) == len(reached)-1 == 134
    assert len(closed) == 94
    # Leaf elimination on the joint tree is independent of the loader's
    # root orientation. Check every simultaneous triple of charged positions.
    nodes = sorted(reached)
    incidence = np.zeros((len(nodes), len(edges)))
    for k, (i, j) in enumerate(edges):
        incidence[nodes.index(i), k] = 1
        incidence[nodes.index(j), k] = -1
    sol = np.linalg.pinv(incidence)
    sources = []
    for path, arms, spare in e.arm_copies.verify():
        charges = np.zeros((len(nodes), 12))
        charges[nodes.index(path[0]), :] = 3
        for arm, delta in zip(arms, (-5, 4, -1, 1, -1, 1, -1, 4, -2), strict=True):
            charges[nodes.index(arm[0]), :] += delta
        for k, site in enumerate(path+spare):
            charges[nodes.index(site), k] -= 3
        field = sol @ charges
        close(incidence @ field, charges, atol=1e-12)
        sources.append(field)
    a, b, c = sources
    joint = a[:, :, None, None]+b[:, None, :, None]+c[:, None, None, :]
    # Branch distribution above is collapsed at the first return. It is the
    # difference from the first placement on each arm that the counter sees.
    work = (joint**2).sum(axis=0)
    delta = np.array([0, -21, -18, -21, -18, -21, -18, -21, 0, 9, 18, 27])
    close(work-work[0, 0, 0], delta[:, None, None]+delta[None, :, None]+delta, atol=1e-10)


def test_empty_region_and_upper_region_have_identical_one_tag_work():
    for length in (1, 2, 3):
        h, blank, _ = e.scale(0, length)
        close(e.scale(0, length, True)[0], h)
        assert blank == 131+9*length
        # The stationary line, including signs, lies above four lower lines.
        levels = np.linalg.eigvalsh(h)
        close(h @ e.R, (.5-length/4)*e.R, atol=1e-15)
        assert levels[3] < .5-length/4 < levels[5]
        for j in (1, 2):
            close(e.scale(j, length)[0], h)
        # 72 times the midpoint must be odd, a sharp blank gives an even value.
        center = F(131+18, 36)-F(1, 24)
        assert (72*center) % 2 == 1 and (2*blank) % 2 == 0
    with pytest.raises(ValueError):
        e.scale(1, 1, True)


def test_open_storage_and_hidden_reference_changes():
    report = e.run()
    close(report["open_gate"], [.00550109, .04570838, .13781107, .16143412], atol=1e-8)
    for row, expected in zip(report["records"], [.25, 0., -.25, .50, .75, 0.], strict=True):
        low, high = row["interval"]
        assert low < expected < high and high-low < 1e-6
    wrong = np.array(report["records"][0]["counts"])
    wrong[-1] = e.SHOTS-wrong[-1]
    with pytest.raises(ValueError, match="dwell"):
        e.timed(wrong)
