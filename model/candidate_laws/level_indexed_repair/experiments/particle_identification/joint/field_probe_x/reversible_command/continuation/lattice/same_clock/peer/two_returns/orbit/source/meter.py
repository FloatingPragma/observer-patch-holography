"""The source controller uses only F's outgoing doors and local groups."""

from itertools import groupby

# (initial grant at F, initial grant at Y, number of rotating samples)
SETTINGS = {
    "zero": (0, 0, 4),
    "home": (0, 0, 6),
    "one": (2, 0, 6),
    "two": (4, 0, 6),
    "three": (6, 0, 6),
    "four": (8, 0, 6),
    "leaf": (0, 2, 6),
    "free": (0, 0, 8),
}


def read(word, doors, y):
    """U follows V around F's doors, after excluding Y. Index groups from one."""
    start = (doors.index(y) + 1) % 3
    u, v = (start + 1) % 3, start
    pay = [tuple(block) for send, block in groupby(word, lambda k: k < 3) if send]
    assert len(pay) >= 22
    left, right = [[False] + [i in block for block in pay] for i in (u, v)]
    a, b = [next(j for j in range(13, 17) if not bits[j]) for bits in (left, right)]
    lag = 3 - ((b - a) % 4)
    assert lag in (1, 2)

    def code(j):
        return sum(
            (left[t] == right[t + lag]) << k for k, t in enumerate((j, j - 2, j - 1))
        )

    (r,) = (j for j in range(15, 19) if code(j) == 1)
    signs = []
    for j in range(15, 19):
        x, b, c = left[j - 2 : j + 1]
        signs.append((x ^ b) + 2 * (b ^ c) + 4 * (c ^ x))
    return r, lag, signs, code, pay


def grants(f, y, r, setting):
    a, b, n = SETTINGS[setting]
    plan = {}
    if a or b:
        plan[22] = (f if a else y, a + b)
    if n < 8:
        plan[r + 20 + 9 * (n - 1) + 2] = (f, 1)
    spare = 9 - a - b - int(n < 8)
    if spare:
        plan[104] = (f, spare)
    return plan
