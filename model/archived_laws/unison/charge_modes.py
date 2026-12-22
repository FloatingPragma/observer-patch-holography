"""What can an ordered sequence of vacancy, single and double reports resolve?"""
from math import log

import numpy as np

from ..chime import memory, sphere


def contacts(info):
    """Read the order from the two lists of the partners at each contact."""
    n = len(info["faces"])
    _, _, slots, _ = memory.chart(info)
    records = []
    for h, peers in enumerate(info["partners"]):
        if len(set(peers)) != 3 or h in peers:
            raise ValueError("need three distinct partners")
        for i, k in enumerate(peers):
            if k > h:
                e = slots[h, info["neighbors"][h].index(k)]
                if e != slots[k, info["neighbors"][k].index(h)]:
                    raise ValueError("different sites")
                records.append((e, h, k, i, info["partners"][k].index(h)))
    edge, a, b, i, j = np.asarray(sorted(records)).T
    if not np.array_equal(edge, np.arange(3*n//2)):
        raise ValueError("missing contact")
    return a, b, i, j


def stages(info):
    a, b, i, j = contacts(info)
    cursor = np.zeros(len(info["faces"]), dtype=int)
    while np.any(cursor < 3):
        take = (cursor[a] == i) & (cursor[b] == j)
        if not take.any():
            raise ValueError("cyclic appointments")
        x, y = a[take], b[take]
        cursor[x] += 1
        cursor[y] += 1
        yield np.column_stack((x, y))


def tally(info, tape):
    """Count predictable choices. Never condition on the duration or the last outcome."""
    n, t = len(info["faces"]), info["passes"]
    a, b, i, j = contacts(info)
    words = sphere._codes(info).reshape(n, t, 3)
    # Arrays use one column per seam. Confirm the other end independently.
    left = words[a, :, i].T
    right = words[b, :, j].T
    x, y = left//27, right//27
    u, v = left//3 % 3, right//3 % 3
    if (np.any(y != left//9 % 3) or np.any(x != right//9 % 3)
            or np.any(v != left % 3) or np.any(u != right % 3)
            or np.any(x+y != u+v)):
        raise ValueError("inconsistent partners")
    lo, hi = tape["lo"], tape["hi"]
    if (lo.shape != (t, len(a)) or hi.shape != lo.shape or not np.isfinite(lo+hi).all()
            or np.any(lo == hi) or np.any(u != (x+y)//2+((x+y)%2)*(lo > hi))):
        raise ValueError("not a native comparison")
    start = words[:, :, 0].T//27
    if not np.array_equal(start[0], info["initial_loads"]):
        raise ValueError("wrong preparation")
    unique_low = np.sum(start == 0, axis=1) == 1
    unique_high = np.sum(start == 2, axis=1) == 1
    # Retain contacts with a sign which was already unique at opening.
    # An annihilation later in this write cannot introduce a replacement.
    low, high = x+y == 1, x+y == 3
    odd = low | high
    lone = (low & unique_low[:, None]) | (high & unique_high[:, None])
    swap = x != u
    # At the lower address a candidate exchange would supply y-x.
    # Choose the sign of the preceding closing or current opening average
    # before the fresh comparator difference is used.
    opening = (lo+hi)/2
    previous = np.zeros_like(opening)
    previous[1:] = tape["close"][:-1]
    result = {}
    for tag, keep in (("vacancy", low), ("double", high), ("all", odd), ("unique", lone)):
        result[tag] = [int(keep.sum()), int((keep & swap).sum())]
    for name, meter in (("opening", opening), ("previous", previous)):
        for label, good in (("decrease", meter*(y.astype(int)-x) < 0),
                            ("increase", meter*(y.astype(int)-x) > 0)):
            take = odd & good
            result[name+"_"+label] = [int(take.sum()), int((take & swap).sum())]
    return result


def interval(n, k, cost=log(1000)):
    """Invert the likelihood ratio against fixed fair odds under predictable sampling."""
    if not 0 <= k <= n or cost <= 0:
        raise ValueError("invalid test")
    if n == 0:
        return [0., 1.]

    def root(outside):
        inside = k/n
        if inside == outside:
            return inside
        for _ in range(60):
            p = (inside+outside)/2
            if p == outside or p == inside:
                break
            contrast = -k*log(2*p)-(n-k)*log(2*(1-p))
            if contrast > cost:
                outside = p
            else:
                inside = p
        return outside
    return [root(0.), root(1.)]


def pool(rows):
    out = {}
    for name in rows[0]:
        n, k = (sum(row[name][j] for row in rows) for j in (0, 1))
        out[name] = dict(choices=n, swaps=k, interval=interval(n, k))
    return out
