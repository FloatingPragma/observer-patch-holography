"""Time-separated common-basis measurements on the four-stop witness."""

import numpy as np

from ..row_26 import past_price as r

WORDS = np.indices((3,) * 6).reshape(6, -1)


def test_staggered_letters():
    for t, x in r.stops():
        if t not in (1, 2):
            continue
        # W is invariant under common rotations. One basis suffices for its slope.
        y = r.step(x, t % 2)
        for j, early in ((2, 3), (3, 2)) if t == 1 else ((2, 1), (3, 4)):
            matches = 0
            for a in range(3):
                keep = WORDS[early] == a
                prob = r.step(x * keep[:, None] * keep, t % 2).diagonal()
                matches += prob[WORDS[j] == a].sum()
            assert matches == (-1) ** (t + j + 1) * 243
            assert -4 * matches == r.scores(x, t % 2)[j - 1]
            same = WORDS[j] == WORDS[early]
            assert x.diagonal()[same].sum() == y.diagonal()[same].sum() == 0


def send(x, t, sender, tag):
    after = r.marginal(x, [k for k in range(6) if k != sender])
    y = np.kron(tag, after) if not sender else np.kron(after, tag)
    for i in range(t, 7):
        y = r.step(y, i % 2)
    return np.trace(tag @ r.marginal(y, [5 - sender])).real


def test_reciprocal_tag():
    tag = np.diag([1, 0, 0])
    for t, x in r.stops():
        if t in (1, 2):
            assert send(x, t, 0, tag) == -r.NORM * r.SIZE / 1584
            assert send(x, t, 5, tag) == r.NORM * r.SIZE / 1584


def test_first_pass_reference():
    # Averaging the tag over the four bases removes the common frame.
    # Prior to that frame each mode has fixed colour counts, so all nine
    # equal-modulus tags give the same pass by diagonal phase symmetry.
    weights = np.array(list(map(float, r.s.reference()[0])))
    u = r.s.modes()
    x = (u * weights[:3]) @ u.conj().T + weights[3] * np.eye(729) / 729
    tags = [*np.eye(3), np.ones(3) / np.sqrt(3)]
    v = [send(x, 2, 0, np.outer(h, h)) for h in tags]
    assert abs((sum(v[:3]) + 9 * v[3]) / 12 - 0.309597102155) < 1e-10
