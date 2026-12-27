"""What can three turn reports predict about two vacancies?"""

from collections import defaultdict
from itertools import combinations

from .trial import step
from ... import law


def homes(pair):
    a, b = pair
    return {a//3} ^ {b//3}


def code(near, path):
    """Sets of authors differing from quiet. At most two differ on either initial turn."""
    a, b, c = map(homes, path[:3])
    b = {h for h in b if a.isdisjoint(near[h])}
    c = a ^ {h for h in c if b.isdisjoint(near[h])}
    return tuple(tuple(sorted(row)) for row in (a, b, c))


def survivor(pair):
    a, b = pair
    if a//3 == b//3:
        return 3*(a//3)+3-a % 3-b % 3
    return None


def back(edges, index, changed):
    """Trace one tag back. changed holds the exceptional home, if any, per transfer."""
    for special in reversed(changed):
        h, k = divmod(edges[index], 3)
        index = 3*h+(k-1 if h == special else k+1) % 3
    return index


def continuations(edges, path, changed=(), known=None, stop=12):
    """Branch only on the previously unread opening tags that can affect a meeting."""
    if len(path) == stop:
        yield path
        return
    if known is None:
        known = {}
    pair = path[-1]
    z = survivor(pair)
    if z is None:
        choices = [(-1, known)]
    else:
        origin = back(edges, z, changed)
        if origin in path[0]:
            raise ValueError("A vacancy cannot supply a tag")
        flip = -1 if len(changed) % 2 else 1
        choices = [(flip*known[origin], known)] if origin in known else [
            (sign, {**known, origin: sign*flip}) for sign in (-1, 1)]
    for sign, branch in choices:
        nxt = tuple(sorted(step(edges, i, sign) for i in pair))
        special = z//3 if sign == 1 else None
        yield from continuations(edges, path+(nxt,), changed+(special,), branch, stop)


def catalogue(near, edges):
    table = defaultdict(list)
    for pair in combinations(range(len(edges)), 2):
        for path in continuations(edges, (pair,)):
            table[code(near, path)].append(path)
    return dict(table)


def free(edges, first):
    """Predict the first observable change without simulating any deflected paths."""
    pair = tuple(i for i, x in enumerate(first) if not x)
    meetings, changes, path = [], [], [pair]
    for t in range(11):
        z = survivor(pair)
        if z is not None:
            meetings.append(t+2)
            tag = first[back(edges, z, (None,)*t)]
            if (-tag if t % 2 else tag) == 1:
                changes.append(t+2)
        pair = tuple(sorted(step(edges, i, -1) for i in pair))
        path.append(pair)
    return path, next(iter(meetings), 0), next(iter(changes), 0)


def verify(edges, frames, options):
    """Reveal held-out slots. The independent replay uses all ternary inputs."""
    forecast, naive, change = free(edges, frames[0])
    path = tuple(tuple(i for i, x in enumerate(row) if not x) for row in frames)
    observed = next((t for t, (a, b) in enumerate(zip(path, forecast, strict=True), 1)
                     if a != b), 0)
    if observed != change or path not in options:
        raise ValueError("First change or turn catalogue failed")
    for row, after in zip(frames[:-1], frames[1:], strict=True):
        sent = [x for i in range(0, len(edges), 3) for x in law.alternate(row[i:i+3])]
        if tuple(sent[j] for j in edges) != after:
            raise ValueError("Ternary forecast failed")
    return naive, change
