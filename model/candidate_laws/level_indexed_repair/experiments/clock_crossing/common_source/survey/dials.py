"""Identify the phase subgroup at consecutive receipt group closes."""


from itertools import groupby, pairwise


def balance(word):
    """Check maximal issue runs from the book on a cleared purchase."""
    surplus = sum(1 if b % 8 < 3 else -1 for b in word)
    bursts = 0
    for outgoing, run in groupby(word, key=lambda b: b % 8 < 3):
        n = sum(1 for _ in run)
        if outgoing:
            assert n == min(3, surplus)
            bursts += 1
            surplus -= n
        else:
            surplus += n
    assert surplus == 0
    steps = [(b-a, d-c) for (a, c), (b, d) in pairwise(closes(word))]
    changes = 0
    for (a, b), (c, d) in pairwise(steps):
        if (a*d-b*c) % 3:
            assert a % 3 or c % 3
            changes += 1
    return bursts, changes


def closes(word):
    issued = received = 0
    endpoints = []
    for i, x in enumerate(word):
        if x % 8 < 3:
            issued += 1
        else:
            received += 1
            if i+1 == len(word) or word[i+1] % 8 < 3:
                endpoints.append((issued, received))
    return endpoints


def obstructed(points):
    steps = [(b-a, d-c) for (a, c), (b, d) in zip(points, points[1:])]
    for k, ((a, b), (c, d)) in enumerate(zip(steps, steps[1:])):
        if (a*d-b*c) % 3:
            return k
    return None


def audit(word):
    points = closes(word)
    k = obstructed(points)
    assert k is not None
    # Second reading. Inspect the door of the next payment directly,
    # together with the credit sector. All such closes in this test
    # have a subsequent payment.
    states = []
    sector = 0
    for a, b in zip(word, word[1:]):
        if a % 8 >= 3:
            sector = (sector+1) % 3
            if b % 8 < 3:
                states.append((b % 8, sector))
    assert len(states) >= k+3
    x, y = states[k]
    offsets = {((r-x) % 3, (s-y) % 3) for r, s in states[k:k+3]}
    for i in range(3):
        for j in range(3):
            assert not offsets <= {((i*t) % 3, (j*t) % 3) for t in range(3)}
    return points
