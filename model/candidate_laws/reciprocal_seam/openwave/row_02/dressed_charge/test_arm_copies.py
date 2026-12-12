"""Check relabeling of the three strict entrances including the free routes."""

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import arm_copies as copies


def test_three_enrollments():
    panels = copies.verify()
    assert [p[:2] for p, _, _ in panels] == [(10, 11), (154, 177), (663, 661)]
    assert [tuple(map(len, copies.arm.fixed.shutters(p, a))) for p, a, _ in panels] == [
        (6, 16), (6, 17), (3, 24)]
    long_path, sides = copies.arm.source()
    used = set(long_path+sum(sides, ())+(2682, 2685))
    for p, a, spare in panels:
        here = set(p+sum(a, ())+spare)
        assert here.isdisjoint(used)
        used.update(here)


def test_branch_reordering_fails():
    path, arms, _ = copies.COPIES[-1]
    with pytest.raises(ValueError, match="order or length"):
        copies.replay(path, (arms[1], arms[0], *arms[2:]))
