"""Cross-check the opposing receivers with individual paths, including backtracks."""

from fractions import Fraction as Q
from itertools import combinations
import json
from math import prod
from pathlib import Path

import pytest

from ..hinge.packet_clock.field import unfold
from ..hinge.packet_clock.propagation import distance
from .beam import Bench, PATH, collect, lane
from .beam_reader import identify, matchings, panel


@pytest.mark.parametrize("control", [False, True])
def test_route_transfer(control):
    folder = Path(__file__).parent
    if control:
        folder = folder.parent / "hinge" / "packet_clock"
    observed = collect(control)
    assert observed == json.loads((folder / "beam.json").read_text())
    score = observed["information"]
    if control:
        assert all(row["ties"] == 20 for row in observed["blind"])
        assert score["ranks"] == [[0] * 4] * 4
        assert score["individual"] == [1, 1, 1]
    else:
        assert all(
            row["correct"] == row["predictions"] == 20 for row in observed["blind"]
        )
        assert score["ranks"] == [
            [1, 2, 2, 3],
            [1, 2, 2, 3],
            [1, 3, 3, 4],
            [1, 4, 4, 5],
        ]
        assert score["individual"] == [20, 10, 20]
        assert score["gap"] == "5941/944784"


def test_reject_undetermined_gain():
    assert not identify({"A": 1, "B": 2}, 0, 0)
    assert not identify({"A": 1, "B": 2}, 1, 3)
    assert identify({"A": 1, "B": 1}, -7, -7) == ["A", "B"]


def walks(s):
    left = distance(s, PATH[-1])

    def extend(path):
        if len(path) == 16:
            yield path
            return
        for j in s.across[path[-1]]:
            if len(path) + left[j] <= 15:
                yield from extend(path + (int(j),))

    return list(extend(PATH[:1]))


def test_two_extra_crossings():
    s = Bench().s
    chart = unfold(s, PATH[6], 9)
    trajectories = walks(s)
    assert len(trajectories) == 71
    strips = {}
    for w in trajectories:
        if any(a == b for a, b in zip(w, w[2:])):
            continue
        i = next(i for i in range(13) if w[i + 1] != PATH[i + 1])
        j = next(j for j in range(13, 0, -1) if w[j + 1] != PATH[j - 1])
        assert (i, j) not in strips
        strips[i, j] = w
    assert set(strips) == {
        (i, j) for i, j in combinations(range(14), 2) if (j - i) % 2 == 0
    }
    assert len(strips) == 42

    def sign(a, b):
        x, _, side, turn, _ = chart[a]
        return (-1) ** (side + (x % 2) * int((lane(s, a, b) + turn) % 3 == 2))

    def weight(path, loaded):
        phase = prod(sign(a, b) for a, b in zip(path, path[1:]))
        return phase * prod(
            Q(2, 4 if h in loaded else 3) - int(a == b)
            for a, h, b in zip(path, path[1:], path[2:])
        )

    receipt = json.loads(Path(__file__).with_name("beam.json").read_text())
    replies = {}
    for mask in combinations(range(6), 3):
        loaded = {PATH[2 * i + k] for i in mask for k in (1, 2)}
        prompt = weight(PATH, loaded)
        total = sum(weight(w, loaded) for w in trajectories) / prompt
        # Two distinct one-step waits, or a two-step wait at one home.
        two_waits = Q(15, 4) - Q(6, 4)
        assert total + two_waits == Q(receipt["readings"]["".join(map(str, mask))][2])
        reply = [Q(0)] * 3
        for (i, j), w in strips.items():
            omitted = len(loaded.intersection(PATH[i + 1 : j]))
            value = Q(4, 9) * (-1) ** ((j - i) // 2 - 1) * Q(4, 3) ** omitted
            assert value == weight(w, loaded) / prompt
            reply[0] += value
            if j == 13:
                reply[1] += value
            if i == 0:
                reply[2] += value
        replies[mask] = reply
    for m in matchings():
        for k in range(3):
            predicted = sum(a * replies[b][k] for b, a in panel(m).items()) / 8
            assert predicted == Q(receipt["contrasts"][m][k])
