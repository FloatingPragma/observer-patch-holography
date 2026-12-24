"""Antipodes from incidence alone. Check signed reversal on the first receipts."""

from collections import deque
import numpy as np
from ..screen import FACES, Screen


def involution(screen):
    contacts = np.zeros((12, 12), dtype=int)
    for a, b, c in FACES:
        contacts[a, b] = contacts[b, c] = contacts[c, a] = 1
    # The unique other original corner outside its two-step neighbourhood.
    mask = (contacts + contacts @ contacts) == 0
    assert np.all(mask.sum(1) == 1)
    opposite = list(map(int, mask.argmax(1)))
    for level in range(screen.level):
        old = Screen(level)
        ends = sorted(
            {
                tuple(sorted((int(a), int(b))))
                for face in old.homes
                for a, b in zip(face, np.roll(face, 1), strict=True)
            }
        )
        mid = {edge: i + old.n_corners for i, edge in enumerate(ends)}
        opposite.extend(mid[tuple(sorted((opposite[i], opposite[j])))] for i, j in ends)
    address = {tuple(sorted(face)): h for h, face in enumerate(screen.homes)}
    p = np.asarray(
        [address[tuple(sorted(opposite[i] for i in face))] for face in screen.homes]
    )
    ids = np.arange(len(p))
    assert np.array_equal(p[p], ids) and np.all(p != ids)
    return p


def check(screen, words):
    # A is the action from sender to receiver, with signs read at the latter.
    p = involution(screen)
    a = {
        (i, j): int(np.sign(words[i, k]))
        for i in range(len(p))
        for k, j in enumerate(screen.across[i])
    }
    assert all(v and a[j, i] == -v for (i, j), v in a.items())
    phase = np.zeros(len(p), dtype=int)
    phase[0] = 1
    queue = deque([0])
    while queue:
        i = queue.popleft()
        for j in screen.across[i]:
            required = -phase[i] * a[i, j] * a[p[i], p[j]]
            if phase[j] == 0:
                phase[j] = required
                queue.append(j)
            assert phase[j] == required
    product = phase * phase[p]
    assert np.all(product == product[0]) and abs(product[0]) == 1
    return p, int(product[0])


def never(screen, words, h):
    """Cayley-Hamilton check for all future free means and triplets."""
    a = np.sign(words)
    x = np.zeros(screen.n_homes, dtype=object)
    x[h] = 1
    reached = np.zeros(screen.n_homes, dtype=bool)
    for _ in range(screen.n_homes):
        reached |= x != 0
        x = (a * x[screen.across]).sum(axis=1)
    # A neighbour mean is necessary and sufficient for some incoming
    # response at a home whose own mean vanishes throughout.
    return ~reached, ~(reached | reached[screen.across].any(axis=1))
