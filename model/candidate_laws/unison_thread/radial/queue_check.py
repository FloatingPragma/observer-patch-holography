"""A second traversal through mutually exposed local slots on receiver 1279."""

import numpy as np


def advance(rows, a, b):
    """Pop a home. Compare when both current local slots point to each other."""
    n = len(rows)
    slot = [0] * n
    ready = list(range(n))
    while ready:
        i = ready.pop()
        s = slot[i]
        if s == 3:
            continue
        j = rows[i][s]
        t = slot[j]
        if t == 3 or rows[j][t] != i:
            continue
        # Both outputs receive the union including the home itself.
        a[i] = a[j] = max(a[i], a[j])
        b[i] = b[j] = max(b[i], b[j])
        slot[i] = s + 1
        slot[j] = t + 1
        ready.append(i)
        ready.append(j)
    if min(slot) != 3:
        raise ValueError("no complete order")


def independent(info, lab, sites, writes):
    T, n, size = lab.shape
    assert n == 1280 and size == 3 and T == info["passes"]
    assert np.array_equal(writes, np.arange(writes[0], T))
    homes = np.empty((T + 1, 2, 2), dtype="<i4")
    out = np.empty((len(writes), 2, 2), dtype="<i4")
    offset = int(writes[0])
    for direction in (1, -1):
        # Reverse time uses negated timestamps, so the same max update applies.
        a = [-1 if direction == 1 else -T - 1] * n
        b = a.copy()
        for t in range(T + 1) if direction == 1 else range(T, -1, -1):
            # A close can always see its own timestamp. Read after injection.
            a[0] = b[1279] = t * direction
            homes[t, :, int(direction < 0)] = (direction * a[1279], direction * b[0])
            if offset <= t < T:
                i = sites[t - offset]
                out[t - offset, :, int(direction < 0)] = (
                    direction * a[i],
                    direction * b[i],
                )
            if direction == 1 and t < T:
                advance(lab[t].tolist(), a, b)
            if direction == -1 and t > 0:
                advance(lab[t - 1, :, ::-1].tolist(), a, b)
    assert (out[:, :, 0] <= writes[:, None]).all()
    assert (out[:, :, 1] >= writes[:, None]).all()
    # The vacancy itself passes only through contacts, hence its history is ordered.
    assert (np.diff(out, axis=0) >= 0).all()
    for col, observer in enumerate((0, 1279)):
        for k in (0, 1):
            assert np.array_equal(out[:, col, k] == writes, sites == observer)
    return out, homes
