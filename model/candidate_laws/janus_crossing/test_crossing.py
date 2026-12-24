"""Check both services, the crossing identity and the independent response reader."""

from itertools import product, combinations
import json

import pytest

from ..janus import law as janus, network
from . import law, reader, trial


@pytest.mark.parametrize("level", [0, 1])
@pytest.mark.parametrize("label", ["ordinary", "quiet", "source", "mixed"])
def test_products(level, label):
    record = json.loads(trial.RECORD.read_text(encoding="utf-8"))
    if label == "ordinary":
        actual = trial.ordinary(level)
    elif label == "quiet":
        actual = trial.quiet(level)
    else:
        actual = trial.bank(level, label == "source")
    assert actual == record[label + str(level)]


def test_opposite_request():
    for p, q in product(range(12), repeat=2):
        other = network.opp[q]
        assert network.side(p, q) == -network.side(p, other)
        assert janus.weight(p, q) == janus.weight(p, other)
        for u in range(12):
            x, y = janus.reports(p, q, u)
            assert janus.reports(p, other, u) == (x, -y)
            assert network.pole(q, x * y) == network.pole(other, -x * y)


def test_star():
    labels = tuple(product((0, 1), repeat=2))
    for group in product(labels, repeat=4):
        routed = law.route([group])
        actual = [*routed, sum(routed) % 2]
        assert actual == [
            int(len(set(group[:i] + group[i + 1 :])) == 3) for i in range(4)
        ]
        assert law.route([group, group]) == [0, 0, 0]


@pytest.mark.parametrize("level", [0, 1])
def test_bilinear_and_visible_pairs(level):
    near = trial.neighbours(level)
    for i, adj in enumerate(near):
        rows = reader.coupling(near, 1 << i)
        assert not any(
            row >> j & 1 or row.bit_count() % 2 for j, row in enumerate(rows)
        )
        assert not reader.apply(rows, 1 << i)
        for j, k in combinations(adj, 2):
            assert j not in near[k] and set(near[j]) & set(near[k]) == {i}
        for j in range(len(near)):
            assert rows[j] == reader.coupling(near, 1 << j)[i]
            assert all(
                (rows[j] >> k & 1) == (row >> j & 1) for k, row in enumerate(rows)
            )


def test_unobservable_source():
    near = trial.neighbours(1)
    u = 0x613421
    d = 0x35781
    a = 0xEFA231
    full = (1 << len(near)) - 1
    trace = reader.forecast(near, u, a, d, 10)
    assert trace == reader.forecast(near, u, a, d ^ full, 10)
    alt = reader.forecast(near, u, a, d ^ a, 10)
    assert trace[:4] == alt[:4] and trace[4:] != alt[4:]
    assert reader.infer(near, u, trace[:4]) is None
    for quiet in (0, full):
        constant = reader.forecast(near, u, quiet, d, 10)
        assert constant == (quiet,) * 11
        assert reader.infer(near, u, constant) is None
    with pytest.raises(ValueError, match="Inconsistent"):
        reader.infer(near, u, (a, trace[1] ^ 4, *trace[2:]))


def test_increment_on_a_nonzero_background():
    near = trial.neighbours(0)
    u = 0x1465
    a = 0x51752
    d = 0x46143
    baseline = reader.forecast(near, u, a, d, 4)
    for v in (1, 17, 0x151):
        changed = reader.forecast(near, u, a ^ v, d, 4)
        assert tuple(
            x ^ y for x, y in zip(changed, baseline, strict=True)
        ) == reader.forecast(near, u, v, d, 4)
    # Changing just one channel need not give the same response.
    assert reader.forecast(near, u, a ^ 1, d ^ 1, 4) != reader.forecast(
        near, u, a ^ 1, d, 4
    )


@pytest.mark.parametrize(
    "options",
    [
        dict(opening=1 << 20),
        dict(launch=(0,)),
        dict(launch=(1, -1)),
        dict(reflector=20),
        dict(dwell=0),
        dict(reflector=1, dwell=2),
    ],
)
def test_invalid_preparation(options):
    with pytest.raises(ValueError):
        law.settle(0, 0, **options)
