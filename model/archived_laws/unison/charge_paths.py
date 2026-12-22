"""Read the signed load from detector activity and a subset of comparison signs."""
from collections import defaultdict, deque
from functools import lru_cache
from itertools import product

import numpy as np


# A home has one load before and after each of its three appointments.
PATHS = tuple(p for p in product(range(3), repeat=4)
              if all(abs(a-b) <= 1 for a, b in zip(p, p[1:])))


def mask(test):
    return sum(1 << i for i, path in enumerate(PATHS) if test(path))


SILENT = mask(lambda p: len(set(p)) == 1)
FIRED = (1 << len(PATHS))-1-SILENT
START = [mask(lambda p: p[0] == x) for x in range(3)]
END = [mask(lambda p: p[-1] == x) for x in range(3)]


@lru_cache(None)
def relation(left, right, winner):
    """Pairs of path sets allowed at one contact or one write boundary."""
    if left == 3:
        return list(zip(END, START))
    if left == -1:
        return list(zip(START, END))
    if winner is None:
        return relation(left, right, True)+relation(left, right, False)
    pairs = []
    for a, b in product(range(3), repeat=2):
        c = (a+b+winner)//2
        x = mask(lambda p: p[left:left+2] == (a, c))
        y = mask(lambda p: p[right:right+2] == (b, a+b-c))
        pairs.append((x, y))
    return pairs


@lru_cache(32768)
def support(domain, left, right, winner):
    result = 0
    for allowed, other in relation(left, right, winner):
        if domain & allowed:
            result |= other
    return result


def neighbors(contacts):
    edges = [[] for _ in range(2*len(contacts[0])//3)]
    for e, (a, b, i, j) in enumerate(np.array(contacts).T.tolist()):
        edges[a].append((b, e, i, j, False))
        edges[b].append((a, e, j, i, True))
    return edges


def reduce_paths(edges, domains, winners, seed=None):
    """Discard a path only if an adjacent report has no compatible path."""
    n = len(edges)
    queue = deque(range(len(domains))) if seed is None else deque([seed])
    pending = set(queue)

    def revise(node, allowed):
        new = domains[node] & allowed
        if new != domains[node]:
            domains[node] = new
            if node not in pending:
                queue.append(node)
                pending.add(node)

    while queue:
        v = queue.popleft()
        pending.remove(v)
        k, h = divmod(v, n)
        domain = domains[v]
        if not domain:
            return False
        if k:
            revise(v-n, support(domain, -1, 0, False))
        if v+n < len(domains):
            revise(v+n, support(domain, 3, 0, False))
        for j, e, s, r, reverse in edges[h]:
            win = None if winners is None else bool(winners[k, e]) ^ reverse
            revise(k*n+j, support(domain, s, r, win))
    return True


def prefix(contacts, fired, winners):
    """Read only the final loads common to all surviving local paths."""
    t, n = fired.shape
    if not t or winners.shape != (t, 3*n//2):
        raise ValueError("unmatched prefix")
    domains = [FIRED if f else SILENT for f in fired.ravel()]
    if not reduce_paths(neighbors(contacts), domains, winners):
        raise ValueError("inconsistent detector reports")
    options = np.array([[(d & col) != 0 for col in END] for d in domains[-n:]])
    return np.where(options.sum(axis=1) == 1, options.argmax(axis=1), -1)


def completions(contacts, initial, fired):
    """Enumerate all later path tables with the stated activity and stop."""
    t, n = fired.shape
    if not t or initial.shape != (n,) or not set(initial) <= {0, 1, 2}:
        raise ValueError("need a known opening and later activity")
    domains = [FIRED if f else SILENT for f in fired.ravel()]
    for h, value in enumerate(initial):
        domains[h] &= START[value]
    edges = neighbors(contacts)

    def visit(table, seed=None):
        if not reduce_paths(edges, table, None, seed):
            return
        i = min((i for i, d in enumerate(table) if d.bit_count() > 1),
                key=lambda i: table[i].bit_count(), default=None)
        if i is not None:
            bits = table[i]
            while bits:
                branch = table.copy()
                branch[i] = bits & -bits
                bits -= branch[i]
                yield from visit(branch, i)
            return
        rows = np.array([PATHS[d.bit_length()-1] for d in table], np.int8).reshape(t, n, 4)
        after = np.vstack([initial, rows[:, :, -1]])
        active = (after == 0).any(axis=1) & (after == 2).any(axis=1)
        if active[:-1].all() and not active[-1]:
            yield rows

    yield from visit(domains)


def order(contacts):
    """Contact labels in a legal order determined by the two partner lists."""
    a, b, i, j = contacts
    cursor = np.zeros(2*len(a)//3, int)
    rows = []
    while np.any(cursor < 3):
        take = np.flatnonzero((cursor[a] == i) & (cursor[b] == j))
        if not len(take):
            raise ValueError("cyclic partner order")
        cursor[a[take]] += 1
        cursor[b[take]] += 1
        rows.extend(take)
    return np.asarray(rows)


def decode(contacts, fired, read, bound=12):
    """Read comparison directions one at a time. Never ask for a load."""
    t, n = fired.shape
    a, b, _, _ = contacts
    unknown = []
    bits = []
    for k in range(min(t, bound)):
        bits.append([read(k, e) for e in range(len(a))])
        q = prefix(contacts, fired[:k+1], np.asarray(bits))
        unknown.append(int((q < 0).sum()))
        if unknown[-1] == 0:
            break
    if not unknown or unknown[-1]:
        return unknown, None
    start = len(unknown)
    path = np.empty((t-start+1, n), np.int8)
    path[0] = q
    flux = np.zeros((t-start, len(a)), np.int8)
    queries = []
    sequence = order(contacts)
    left, right = a[sequence], b[sequence]
    for k in range(start, t):
        ask = fired[k]
        # At a silent end every gain vanishes. An active end needs at
        # least one change among the remaining active neighbours.
        use = sequence[ask[left] & ask[right]]
        remaining = np.bincount(np.r_[a[use], b[use]], minlength=n)
        changed = np.zeros(n, bool)
        for e in use:
            x, y = a[e], b[e]
            remaining[x] -= 1
            remaining[y] -= 1
            u, v = q[x], q[y]
            if abs(u-v) == 1:
                if ((not changed[x] and remaining[x] == 0)
                        or (not changed[y] and remaining[y] == 0)):
                    z = v
                else:
                    z = min(u, v)+int(read(k, e))
                    queries.append((k, int(e)))
            else:
                z = (u+v)//2
            if z != u:
                flux[k-start, e] = z-u
                q[x], q[y] = z, u+v-z
                changed[x] = changed[y] = True
        if not np.array_equal(changed, ask):
            raise ValueError("unexplained detector")
        path[k-start+1] = q
    return unknown, (path, flux, queries)


def predict(stages, opening):
    """Mean of the next signed charge map before the next trigger is known."""
    mean = opening.astype(float)
    for pairs in stages:
        x, y = pairs.T
        mean[:, x] = mean[:, y] = (mean[:, x]+mean[:, y])/2
    return mean


def forecast(stages, openings, targets):
    """Paired, one-write squared losses for the maps at all homes."""
    if openings.shape != targets.shape or openings.ndim != 2:
        raise ValueError("unmatched closing records")
    stages = list(stages)
    scores = {name:dict(separation=0., gain=0.) for name in ("stay", "uniform", "reverse")}
    for start in range(0, len(openings), 128):
        use = slice(start, start+128)
        q = openings[use].astype(float)-1
        mean = predict(stages, q)
        options = dict(stay=q, uniform=q.mean(axis=1, keepdims=True),
                       reverse=predict(reversed(stages), q))
        error = targets[use].astype(float)-1-mean
        for key, other in options.items():
            diff = mean-other
            scores[key]["separation"] += float(np.sum(diff**2))
            scores[key]["gain"] += float(np.sum(diff*(diff+2*error)))
    return scores


def tracks(contacts, initial, flux):
    """Stop a segment whenever the same charge appears at both ends."""
    a, b, _, _ = contacts
    q = initial.astype(int).copy()
    initial = q-1
    possible = {int(h):{int(h)} for h in np.flatnonzero(initial)}
    # (mark, segment number) is an index for summing reports, never a detector.
    segments = defaultdict(list)
    here = {h:(int(initial[h]), h) for h in possible}
    serial = len(initial)
    meetings = losses = 0
    sequence = order(contacts)
    for k, row in enumerate(flux):
        # Restrict to moving contacts and possible same-charge meetings.
        moving = np.flatnonzero(row)
        live = q != 1
        live[a[moving]] = live[b[moving]] = True
        for e in sequence[(live[a] & live[b])[sequence]]:
            x, y = int(a[e]), int(b[e])
            u, v = q[x], q[y]
            if u == v and u != 1:
                possible[x] = possible[y] = possible[x] | possible[y]
                for h in (x, y):
                    here[h] = (int(u)-1, serial)
                    serial += 1
                meetings += 1
            if not row[e]:
                if abs(u-v) == 2:
                    raise ValueError("missed loss")
                continue
            if np.sign(v-u) != row[e]:
                raise ValueError("wrong transfer")
            if abs(u-v) == 2:
                for h in (x, y):
                    del possible[h], here[h]
                q[x] = q[y] = 1
                losses += 1
            else:
                start, end = (x, y) if u != 1 else (y, x)
                here[end] = here.pop(start)
                possible[end] = possible.pop(start)
                segments[here[end]].append((k, int(e), 1 if start == y else -1, start, end))
                q[x], q[y] = v, u
    return segments, losses, meetings, possible
