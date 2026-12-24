"""Check the exact rank, competing readings and fresh panel predictions."""

import pytest
import sympy as sp

from . import recover, sparse, panels
from .release import all_records
from .spectrum import spectrum, anchors


@pytest.mark.parametrize("n", (20, 80))
def test_withheld_homes_and_stored_counters(n):
    _, logs = all_records(n)
    topology, errors, lengths = recover.grade(logs)
    if n == 20:
        assert topology == (12, 30, 20) and errors == {42: 20} and lengths == {6: 20}
    else:
        assert (
            topology == (42, 120, 80)
            and errors == {168: 60, 162: 20}
            and lengths == {12: 60, 10: 20}
        )
    _, arms = sparse.plans(n)
    assert len(arms) == (3 if n == 20 else 4)
    a, b = panels.questions(n)
    assert len(a) == len(b) == topology[0]
    assert not set(a) & set(b)
    assert not set(a) & arms[0] and not set(b) & arms[1]
    # Check every family against the full schedule at the matching cutoff.
    for names, d, limit in zip((a, b), panels.tables(n), (3, 5)):
        for label, row in zip(names, d, strict=True):
            actual = [
                int(any(label in dict(page) for page in record[:limit]))
                for record in logs
            ]
            assert actual == row


@pytest.mark.parametrize("n", (20, 80))
def test_panels(n):
    d = panels.tables(n)
    left, right = panels.expected(n, 0), panels.expected(n, 1)
    assert left["selection"] == right["selection"]
    assert (
        panels.predict(d, left["observed"]) == left["prediction"] == right["observed"]
    )
    assert panels.weights(d[1], right["observed"]) == panels.weights(
        d[0], left["observed"]
    )
    assert len(right["observed"]) == 8 and all(
        len(row) == n for row in right["observed"]
    )


@pytest.mark.parametrize("n", (20, 80))
def test_strongest_contrast(n):
    a, b = panels.tables(n)
    r, G, left, largest, other = spectrum(a)
    k, K, right, peak, runner = spectrum(b)
    assert largest[0] > other[1] and peak[0] > runner[1]
    assert r == k == 3 and G == K
    poles = anchors(G, a)
    if n == 20:
        # The weaker triple also fits the anchor pattern after relabelling.
        rank, alternative, *_ = spectrum(a, other=True)
        assert rank == 3 and alternative != G
        anchors(alternative, a)
    else:
        for i in poles:
            for j in set(range(len(a))) - set(poles):
                for values, lo, hi in ((left, 1209, 1210), (right, 1048, 1049)):
                    assert values[j][0] / values[i][1] > sp.Rational(lo, 1000) ** 2
                    assert values[j][1] / values[i][0] < sp.Rational(hi, 1000) ** 2


def test_bad_streams_fail_closed():
    from .release import identify

    with pytest.raises(ValueError, match="Indistinguishable"):
        identify([[{"a": 1, "b": 1}], [{"a": 1, "b": -1}]])
    # A different answer on a repeated report cannot be silently merged.
    with pytest.raises(ValueError, match="Incompatible"):
        recover.assemble({1: ([(1, 1)], []), 2: ([(1, -1)], [])}, 0)
