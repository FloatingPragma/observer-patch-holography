"""Cross-check every lab column without the packet scheduler or the material code."""

from itertools import product
import numpy as np
from ..chime import sphere

LINE = [0, 3, 1, 12, 6, 7, 4, 72, 112, 115, 114, 126, 121, 123, 120, 276]


def predict(info):
    n = len(info["neighbors"])
    total = info["passes"]
    codes = sphere._codes(info)
    target = np.zeros((total, n, 230), dtype="<i4")
    target[:, :, 0] = np.arange(1, total + 1)[:, None]
    for i, (l, rev, s) in enumerate(product((6, 15), (False, True), range(4))):
        if s == 3:
            continue
        x, y = (LINE[l], 0) if rev else (0, LINE[l])
        t = [2, 7, 40][s] - 1
        w = [0, 2, 1][s]
        for j, (when, home) in enumerate([(t, x), (t + l, y), (t + l + w, y), (t + 2 * l + w, x)]):
            if when < total:
                target[when, home, 166 + 4 * i + j] = 1
    defects = []
    for i in range(10):
        line = LINE[:7][::-1] if i == 3 else LINE[::-1] if i == 4 else LINE
        source = line[0]
        lo, hi = sorted(set(info["neighbors"][source]) - {line[1]})
        selected = 12 if int(codes[hi, 0]) % 3 > int(codes[hi, 0]) // 3 % 3 else 4
        fired = [0, 4, 12, 4, 12, selected, 12, 12, 0, 3][i]
        refund = {0: 0, 3: 0, 4: 2, 12: 3}[fired]
        x = target[:, :, 1 + 15 * i : 16 + 15 * i]
        x[0, hi, 0] = fired
        x[1, source, 12] = fired
        x[1, source, 1] = 3 if i == 9 else 0
        x[2, hi, 2] = refund
        x[1, source, 3] = 1
        mirror = {}
        for d in [6, 15]:
            if d < len(line):
                mirror[d] = min(set(info["neighbors"][line[d]]) - set(line))
                x[0, mirror[d], 14] = 16
        p = fired + refund - x[1, source, 1] if i != 8 else 6
        e = 8 + fired - refund - x[1, source, 1] if i != 8 else 10
        m = 4 if i == 8 else e if i == 7 else 8
        if p:
            x[1 + e, line[p], 6] = 1
            x[1 + e, line[p], 13] = 16 - p
            x[2 + e, mirror[p], 8] = p
        last = 1
        for sign in ([1, -1] if p else [1]):
            coord = lambda j, n: min(j, n) if i == 6 else j * n // e
            for j in range(1, e + 1):
                move = coord(j, p) - coord(j - 1, p)
                turn = coord(j, m) - coord(j - 1, m)
                addr = line[coord(j, p) if sign == 1 else p - coord(j, p)]
                last += 1
                x[last, addr, 4] = 1
                x[last, addr, 5] = turn
                x[last, addr, 7] = sign * move
            # All subintervals of one leg, including intervals that start inside it.
            if sign == 1 and i in (0, 1, 2, 6, 7, 8):
                bad = []
                for b in range(1, e + 1):
                    for a in range(b):
                        gap = (
                            (b - a) ** 2
                            - (coord(b, p) - coord(a, p)) ** 2
                            - (coord(b, m) - coord(a, m)) ** 2
                        )
                        if gap < 0:
                            bad.append((a, b, int(gap)))
                defects.append(
                    dict(
                        arm=i, bad=len(bad), first=bad[:1], steps=sum(b == a + 1 for a, b, g in bad)
                    )
                )
        x[last, source, 9] = 1
        x[last + 1, lo, 10] = (e - p) // 2
        x[last + 1, hi, 11] = (e + p) // 2
    return target, defects
