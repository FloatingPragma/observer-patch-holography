"""Support and local answer audit for the path-dependent energy comparison."""

from .motion import collect


def test_motion_records_and_unilateral_controls():
    assert collect() == dict(
        sha256="51a5341fe71fb5692364d3fcdd23fd356099f3ae38a589101501cf1bb7c910cc",
        distinct_words=4874,
        references=40,
        eccentricity=6,
        anchor_checks=120,
        words=12288,
        travelled=2540,
        steps=7790,
        answers=209503,
        waits=22030,
        stops=6144,
    )
