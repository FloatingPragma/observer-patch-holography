"""A circulation and a meter walk on the contacts of a complete sphere."""

from collections import deque
import numpy as np
from ...chime import sphere
from ...unison.candidate import appointments
from ..balance import design, loops


def require(test, name):
    if not test:
        raise ValueError(name)


def chart(ballot):
    faces = sphere.sphere(1).tolist()
    info = dict(level=1, faces=faces, neighbors=sphere.adjacency(faces), ballots=list(ballot))
    visits, order, idx, sides, area = appointments(info)
    info["partners"] = visits
    incidence, _ = design(info)
    C = loops(info, incidence).astype(int)
    # Choose the sign of each corner loop coherently. The recorded
    # instrument still uses its own orientation at each corner.
    adj = [{} for _ in area]
    for e, (i, j) in enumerate(sides):
        adj[i][j] = adj[j][i] = e
    sign = np.zeros(len(area), int)
    distance = np.full(len(area), -1)
    sign[0], distance[0] = 1, 0
    queue = deque([0])
    while queue:
        i = queue.popleft()
        for j, e in adj[i].items():
            if distance[j] == -1:
                sign[j] = -sign[i] * C[e, i] * C[e, j]
                distance[j] = distance[i] + 1
                queue.append(j)
    require(min(distance) == 0 and not (C @ sign).any(), "orientation")
    h = sign * np.minimum(distance, 4)
    gains = C @ h
    require(not (incidence @ gains).any() and abs(gains).max() == 1, "circulation")
    walk = [int(np.flatnonzero(distance == 4)[0])]
    probe = np.zeros(len(sides), int)
    while walk[-1] != 0:
        i = walk[-1]
        j = min(k for k in adj[i] if distance[k] == distance[i] - 1)
        e = adj[i][j]
        probe[e] = sign[i] * C[e, i]
        walk.append(j)
    require(probe @ gains == 4 and abs(probe @ C).sum() == 2, "endpoint cancellation")
    least = distance[np.array(faces)].min(axis=1)
    vacancy = int(least.argmax())
    require(least[vacancy] >= 5, "no protected vacancy")
    return order, idx, gains, vacancy, walk[::-1], probe


def prepare(ballot, orientation, run):
    require(type(orientation) is int and orientation in (-1, 1), "orientation")
    require(type(run) is bool, "circuit or hold")
    order, idx, gains, vacancy, _, _ = chart(ballot)
    gains *= orientation
    # A home sending first needs a double. A home receiving first
    # needs a single. One unused corner pocket holds the vacancy.
    initial = np.zeros(len(ballot), int)
    for (i, j), k in zip(order, idx, strict=True):
        if gains[k]:
            if not initial[i]:
                initial[i] = 1 + int(gains[k] < 0)
            if not initial[j]:
                initial[j] = 1 + int(gains[k] > 0)
    require(initial[vacancy] == 0, "occupied vacancy")
    initial[initial == 0] = 1
    initial[vacancy] = 0

    # Specify only comparisons at odd contacts. Equal loads and all
    # pairs after release retain their ordinary draws.
    loads = initial.copy()
    choices = np.zeros(len(idx), int)
    for (i, j), k in zip(order, idx, strict=True):
        a, b = loads[i], loads[j]
        f = gains[k] if run else 0
        if a == b:
            require(f == 0, "equal loads cannot move")
            continue
        require(abs(a - b) == 1 and f in (0, b - a), "impossible comparison")
        choices[k] = a + f - (b - f)
        loads[i] += f
        loads[j] -= f
    require(np.array_equal(initial, loads), "open route")
    return initial, choices


class Draws:
    """Conditional Gaussian offers from a fixed prescribed prefix.
    Hand signs are always generated in the ordinary independent stream.
    """

    def __init__(self, seed, orientation, length, run):
        require(type(length) is int and length > 0, "length")
        self.generator = np.random.default_rng(seed)
        self.generator.integers(7, size=80)
        self.ballot = self.generator.permutation(80)
        self.initial, self.choice = prepare(self.ballot, orientation, run)
        self.left = length

    def integers(self, high, size):
        require(high == 7 and size == 80, "opening")
        return np.array([0, 1, 6])[self.initial]

    def permutation(self, n):
        require(n == 80, "ballot")
        return self.ballot.copy()

    def normal(self, size):
        values = self.generator.normal(size=size)
        if self.left and size == (2, len(self.choice)):
            # Exchanging the two iid offers where necessary samples
            # their conditional law exactly. The pair mean is preserved.
            flip = self.choice * (values[0] - values[1]) < 0
            values[:, flip] = values[::-1, flip]
            self.left -= 1
        return values
