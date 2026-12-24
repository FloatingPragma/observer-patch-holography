"""Falsification tests for the record comparison, independent of the weight."""

import json
from pathlib import Path
import numpy as np
from flint import fmpq as Q
import pytest

from ..hinge import law
from ..hinge.screen import Screen
from . import book_trial, books, kernel


@pytest.fixture(scope="module")
def record():
    screen = Screen(0)
    data, _ = kernel.release(screen, law.opening(screen, 14130321), 3)
    return screen, data


def test_corner_needed(record):
    screen, data = record
    first = data[0]
    h, k = 0, 0
    j, b = screen.across[h, k], screen.back[h, k]
    other = first.copy()
    other[h, :, k] *= -1
    other[j, :, b] *= -1
    # Without the votes, each endpoint sees an opposite sign across the edge.
    assert np.array_equal(abs(other), abs(first))
    local = np.sign(other[:, 0, :])
    assert np.all(local == -local[screen.across, screen.back])
    with pytest.raises(books.Tied):
        books.Links(screen, other)
    for endpoint in (j, h):
        damaged = first.copy()
        damaged[endpoint] = other[endpoint]
        assert np.array_equal(books.Links(screen, damaged).first, first)


def test_ordered_bound(record):
    screen, data = record
    links = books.Links(screen, data[0])
    for h in range(screen.n_homes):
        for t in range(len(data)):
            damaged = data.copy()
            damaged[t, h] = Q(0)
            assert np.array_equal(
                books.Links(screen, damaged[0]).ordered(damaged), data
            )
    # An alternative last response on one slot satisfies the same checks.
    changed = data.copy()
    y = links.align(changed[-1])
    y[0, 0, :] += Q(1)
    changed[-1] = links.receive(y)
    assert np.array_equal(links.ordered(changed), changed)
    addresses = np.where((changed[-1] != data[-1]).any(axis=(1, 2)))[0]
    assert len(addresses) == 3
    ambiguous = data.copy()
    ambiguous[-1, addresses[:2]] = changed[-1, addresses[:2]]
    assert np.array_equal(links.ordered(ambiguous), changed)


def test_editor_cannot_invent_a_next_reading(record):
    screen, data = record
    no_scale = data.copy()
    no_scale[1:] = Q(0)
    with pytest.raises(books.Tied):
        books.decode(screen, no_scale)
    assert books.resolve([{1}, {2}, None, None, None, None]) == {1, 2}
    assert books.resolve([{1}] + [None] * 5) is None
    assert books.resolve([{1}, {1}, {2}, None, None, None]) == {1}
    with pytest.raises(ValueError):
        books.resolve([None] * 5)


def test_scale_elimination():
    a, b, c = ([Q(i) for i in v] for v in [(1, 0, 1), (1, 1, 1), (0, 0, 0)])
    for i in (0, 1, 2):
        for j in (0, 1, 2):
            for x in (a, b, c):
                for y in (a, b, c):
                    p, q = Q(i + 1, 2), Q(j + 1, 3)
                    d = [p * v - q * w for v, w in zip(x, y, strict=True)]
                    got = books.scales(x, y, d)
                    assert got is None or got == {p}
    assert books.scales(a, b, [Q(1), Q(1), Q(2)]) == set()
    assert books.scales(c, c, a) == set()


def test_first_turn(record):
    screen, data = record
    assert np.array_equal(book_trial.predict(screen, data[:1], False), data[1])
    links = books.Links(screen, data[0])
    q = links.launch
    r = q.sum(axis=1, keepdims=True) - 4
    x = data[0]
    sent = links.align(x)
    start = (r + 3) * (q * q).sum(axis=1, keepdims=True)
    s = 1 + (x * x - sent * sent).sum(axis=(1, 2))[:, None] / start
    # Failed forecast used r*q, omitting the launch turn.
    z = 2 * (x.sum(axis=2) + s * r * q) / (3 + r * s * s)
    assert not np.array_equal(links.receive(z[:, :, None] - x), data[1])


@pytest.mark.parametrize("control", [False, True])
def test_held_books(control):
    here = Path(__file__).parent
    if control:
        here = here.parent / "hinge_pairs"
    reference = json.loads((here / "book_return.json").read_text())
    assert [r["seed"] for r in reference] == [
        14130318,
        14130319,
        14130320,
        14130322,
        14130323,
    ]
    for i, r in enumerate(reference):
        # Replay the original and the reserved 20-home releases on every build.
        # The full replay includes the longer 80- and 320-home runs.
        if r["level"] == 0 or control:
            if book_trial.experiment(r["level"], control, i >= 3) != r:
                pytest.fail("Changed book comparison")
        assert r["control"] == control
        assert set(r["tests"]) == {"clean", "copy", "flip"}
        assert all(
            isinstance(trace, list) and len(trace) == 3 for trace in r["tests"].values()
        )
        for name, result in r["forecasts"].items():
            if (name == "fixed") == control:
                assert result["exact"] == result["projective"] == r["homes"]
            else:
                assert result["exact"] == result["projective"] == 0
