"""Read the Janus collection order from three real coordinates per home."""

from itertools import combinations, product

from .readings import decode


# For each screen fix four marks and a rational cosine cut per collection lag.
# The cuts describe the two finite charts. They are not elapsed times.
MARKS = {20: (0, 10, 13, 14), 80: (3, 43, 55, 59)}
CUTS = {
    20: (196, 100, 1, -100, -196, -200),
    80: (196, 180, 154, 108, 60, 1, -60, -108, -154, -180, -196, -200),
}


def directions(near, marks, opposite):
    points = [(0, 0, 0)]*len(near)
    for i, v in zip(marks, product((1, -1), repeat=2), strict=True):
        x, y = v
        points[i] = (x, y, x*y)
        points[opposite[i]] = (-x, -y, -x*y)
    for _ in range(25):
        points = [tuple(sum(points[j][a] for j in [i, *row]) for a in range(3))
                  for i, row in enumerate(near)]
    return points


def dot(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))


def compare(a, b, p, q):
    # Compare a/sqrt(b) to p/q using the strictly increasing signed square.
    return a*abs(a)*q*q-p*abs(p)*b


def chart(seals):
    """Use only the delivered seals and the fixed screen convention."""
    near = decode(seals)
    n = len(near)
    if n not in MARKS:
        raise ValueError("Unsupported number of homes")
    opposite = {}
    for i in MARKS[n]:
        seen = front = {i}
        while front:
            last = front
            front = {h for j in front for h in near[j]} - seen
            seen = seen | front
        if len(last) != 1 or len(seen) != n:
            raise ValueError("No unique opposite")
        opposite[i], = last
    return directions(near, MARKS[n], opposite)


def first(points, i, j):
    """First collection lag at which the receiver includes the author's seal."""
    u, v = points[i], points[j]
    a, b = dot(u, v), dot(u, u)*dot(v, v)
    if not b:
        raise ValueError("No direction")
    for lag, cut in enumerate(CUTS[len(points)]):
        if compare(a, b, cut, 200) >= 0:
            return lag
    raise ValueError("Outside the final cut")


def selections(marks):
    for k in (1, 2, 3):
        for part in combinations(marks, k):
            yield part, set(marks)-set(part)


def witnesses(dist, marks, margin):
    """The same home at opposite lags realizes both required comparisons."""
    for part, outside in selections(marks):
        for h, row in enumerate(dist):
            lag = max(1, max(row[j] for j in part))
            if lag <= (len(CUTS[len(dist)])-1)//2 and min(row[j] for j in outside) >= lag+margin:
                yield part, h, lag
                break
        else:
            raise AssertionError((marks, part))
