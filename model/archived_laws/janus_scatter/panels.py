"""List incoming Scatter frames from a panel whose complement is a matching."""

from itertools import product

from .reader import permute, wiring


def ring(near, h, k):
    """Directed contacts on the positive-turn face from outgoing slot k."""
    start = h, k
    contacts = []
    while True:
        assert len(contacts) < 6
        contacts.append(3*h+k)
        j = near[h][k]
        h, k = j, (near[j].index(h)+1) % 3
        if (h, k) == start:
            return tuple(contacts)


def witness(near, h, j):
    """Negative opening y slots, numbered 3*home+slot. Both hidden signs are +."""
    a = ring(near, h, (near[h].index(j)-1) % 3)
    b = ring(near, j, (near[j].index(h)-1) % 3)
    assert len({k//3 for k in a+b}) == len(a+b)
    return tuple(sorted(a+b))


def groups(n):
    """Two disjoint panels in the contact order of the 20- and 80-home charts."""
    coarse = {1, 2, 5, 6, 9, 10, 12, 14, 18, 19}
    if n == 20:
        selected = coarse
    elif n == 80:
        selected = {i for i in range(n) if (i // 4 in coarse) == (i % 4 != 3)}
    else:
        raise ValueError("Expected 20 or 80 homes")
    return tuple(sorted(selected)), tuple(i for i in range(n) if i not in selected)


def _check(near, observations):
    if not isinstance(observations, dict) or not observations:
        raise ValueError("Expected a nonempty panel")
    try:
        rows = [tuple(row) for row in near]
        seen = {h: tuple(map(tuple, history)) for h, history in observations.items()}
    except TypeError as exc:
        raise ValueError("Expected contact rows and sequences of sign triples") from exc
    homes = range(len(rows))
    for i, row in enumerate(rows):
        if (len(row) != 3 or any(type(j) is not int or j not in homes for j in row)
                or len(set(row)) != 3 or i in row or any(i not in rows[j] for j in row)):
            raise ValueError("Expected three reciprocal contacts per home")
        if i not in seen and sum(j not in seen for j in row) > 1:
            raise ValueError("Hidden homes must induce only isolated vertices and edges")
    width = len(next(iter(seen.values())))
    for h, history in seen.items():
        if type(h) is not int or h not in homes or width < 2 or len(history) != width:
            raise ValueError("Expected named homes with equal windows of length at least two")
        for triple in history:
            if len(triple) != 3 or any(type(x) is not int or x not in (-1, 1) for x in triple):
                raise ValueError("Expected three incoming signs")
    return wiring(rows), seen, width


def _options(component, edges, seen, sent, width, fixed):
    # At local offset zero the next panel reception gives every outgoing
    # sign except the two directions of a hidden edge. Try those four pairs.
    guesses = ((),) if len(component) == 1 else product((-1, 1), repeat=2)
    for guess in guesses:
        out = {h: tuple(seen[j][1][k] if j in seen else guess[i] for j, k in edges[h])
               for i, h in enumerate(component)}
        first = {h: permute(out[h], fixed, inverse=True) for h in component}
        # A hidden sign moves to the other endpoint at each step. An
        # ambiguous comparison retains both possibilities until separated.
        for r in range(1, width-1):
            incoming = {h: tuple(sent[j][r-1][k] if j in seen else out[j][k]
                                 for j, k in edges[h]) for h in component}
            out = {h: permute(incoming[h], fixed) for h in component}
            if any(out[h][i] != seen[j][r+1][k] for h in component
                   for i, (j, k) in enumerate(edges[h]) if j in seen):
                break
        else:
            yield first


def recover(near, observations, fixed=False):
    """Yield every complete first incoming frame compatible with this fragment.

    observations[h][r] has the three incoming signs in near[h] order. The
    fragment may start late. No opening or earlier record enters the inverse.
    Malformed inputs raise ValueError. Inconsistent readings yield no frames.
    """
    edges, seen, width = _check(near, observations)
    sent = {h: [permute(row, fixed) for row in history[:-1]] for h, history in seen.items()}
    for h, history in sent.items():
        for i, (j, k) in enumerate(edges[h]):
            if j in seen and any(row[i] != seen[j][r+1][k] for r, row in enumerate(history)):
                return

    choices = []
    for h, row in enumerate(edges):
        if h in seen:
            continue
        component = (h,) + tuple(j for j, _ in row if j not in seen)
        if h != min(component):
            continue
        options = list(_options(component, edges, seen, sent, width, fixed))
        if not options:
            return
        choices.append(options)

    first = {h: history[0] for h, history in seen.items()}
    for parts in product(*choices):
        for part in parts:
            first.update(part)
        yield tuple(first[h] for h in range(len(edges)))
