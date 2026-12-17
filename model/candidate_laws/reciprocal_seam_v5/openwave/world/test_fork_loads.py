"""On the guarded negative fork the two first arm reports need only local loads."""

from math import sqrt

import pytest

from . import fork as f
from . import fork_action as action


def test_first_arm_coincidence_and_later_disturbance():
    f.registration()
    raw = f.law.primary((0, 0, 0, 0, 6), f.EDGES, (0,) * 4)
    start = {
        (w, links, tape): sqrt(2) * amp
        for (w, links, tape), amp in raw.items()
        if links[0] == 0
    }
    # Calibrate E's first loss on a separate copy, without reading either arm.
    early = f.law.distribution(f.law.release(start, f.EDGES, 1))
    p = sum(prob for (w, _), prob in early.items() if w[f.E] != 5)
    first = f.law.release(start, f.EDGES, 3)
    rates = f.law.distribution(first)
    k, _ = action.first_actions(5)
    joint = [0.0] * 4
    for (w, _), prob in rates.items():
        assert sorted(w) == [0, 0, 0, 4, 5]
        # No occupied label occurs twice. An arm is unequal iff nonempty.
        bits = []
        for i, j in f.EDGES[2:]:
            bit = f.law.LOADS[w[i]] + f.law.LOADS[w[j]] > 0
            assert bit == (action.record(w[i]) != action.record(w[j]))
            bits.append(int(bit))
        joint[2 * bits[0] + bits[1]] += prob
    # For primary placements A,B,C,D the both-occupied probabilities are
    # 0,p,p²,p(1-p). Their uniform average is p/2.
    assert joint[0] == 0
    assert abs(joint[3] - p / 2) < 1e-13
    assert abs(joint[2] + joint[3] - k[2].mean()) < 1e-13
    assert abs(joint[1] + joint[3] - k[3].mean()) < 1e-13

    # Keep all four individual loads after BD and AC. Ignoring the record
    # gives identical sharp outcomes there, but affects the next EA contact.
    marked = {
        (w, links, tape + (tuple(f.law.LOADS[x] for x in w[:4]),)): amp
        for (w, links, tape), amp in first.items()
    }
    assert f.law.distribution(marked) == rates

    def second_at_e(state):
        terminal = f.law.distribution(f.law.release(state, f.EDGES, 1))
        return sum(prob for (w, _), prob in terminal.items() if w[f.E] == 5)

    assert second_at_e(first) == pytest.approx(0.252855770001, abs=1e-12, rel=0)
    assert second_at_e(marked) == pytest.approx(0.282505183565, abs=1e-12, rel=0)
