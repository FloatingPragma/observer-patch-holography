"""An exact interval for one withheld commitment in a reciprocal relay model."""
from itertools import combinations

from ...janus.fields.transit.erasure import contacts


PATHS = {
    20: ((0, 1, 3, 10, 16, 19), (0, 5, 7, 14, 17), (0, 2, 8)),
    80: ((0, 4, 12, 15, 13, 41), (0, 3, 1, 20, 28), (0, 8, 11)),
}


def relays(n, b):
    """Integer endpoint witnesses for the whole interval. These are rival delays."""
    near = contacts(n)
    delays = [[510]*3 for _ in near]
    profiles = ((b, 940, 940, 940, 1000), (840, 840, 840, 1000), (530, 1000))
    for path, costs in zip(PATHS[n], profiles, strict=True):
        for i, j, cost in zip(path[:-1], path[1:], costs, strict=True):
            delays[i][near[i].index(j)] = delays[j][near[j].index(i)] = cost
    return delays


def arrivals(near, delays, steps):
    """Report the three arrivals at every home, including ties."""
    prior = [0]*len(near)
    for _ in range(steps):
        rows = [tuple(prior[j]+cost for j, cost in zip(row, weights, strict=True))
                for row, weights in zip(near, delays, strict=True)]
        yield rows
        prior = list(map(max, rows))


def interval(n):
    """Verify both endpoint schedules and return the strict bounds from home 0."""
    near = contacts(n)
    steps = {20: 5, 80: 8}[n]
    low, high = (list(arrivals(near, relays(n, b), steps)) for b in (650, 700))
    for r, (left, right) in enumerate(zip(low, high, strict=True), 1):
        for h, (a, b) in enumerate(zip(left, right, strict=True)):
            # Every comparison has a constant sign in the open segment.
            for i, j in combinations(range(3), 2):
                if (a[i]-a[j])*(b[i]-b[j]) < 0:
                    raise ValueError("Arrival order crosses")
            if (r, h) != (3, 0) and max(a) != max(b):
                raise ValueError("A disclosed commitment differs")
    for run in (low, high):
        # The recurrence commutes with adding a constant. Check the last
        # comparison pattern as well before extending beyond these steps.
        if any(max(b) != max(a)+1000 for a, b in zip(run[-2], run[-1], strict=True)):
            raise ValueError("The continuation is not established")
    # Interior ties agree at the endpoints. Strict inequalities may become
    # equalities at one endpoint. Read the resulting interior order at home 0.
    first, _, third, fourth = [tuple(x+y for x, y in zip(l[0], h[0], strict=True))
                               for l, h in zip(low[:4], high[:4], strict=True)]
    if not (first[1] > first[0] > first[2] and third[0] > third[2] > third[1]
            and fourth[2] > fourth[1] > fourth[0]):
        raise ValueError("Different order at the witness")
    # Given the other commitments, these two delays are fixed by their wins.
    t = [[0]*n]+[list(map(max, step)) for step in low]
    i, j, k = near[0]
    middle = t[1][0]
    last = t[4][0]-t[3][k]
    lower = t[2][k]+last
    upper = t[2][i]+t[3][j]+middle-t[3][i]
    if (lower, upper) != (t[3][0], max(high[2][0])):
        raise ValueError("Endpoint witnesses are not sharp")
    return lower, upper
