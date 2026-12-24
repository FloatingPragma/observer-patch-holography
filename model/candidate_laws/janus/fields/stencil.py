"""Test the six-direction equation as integer equality for every source at once."""

from collections import Counter
from itertools import combinations
import json

from .geometry import HERE, Screen, addresses

V = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def terms():
    table = Counter()
    for k in range(7):
        for group in combinations(V, k):
            dx = sum(a for a, b in group)
            dy = sum(b for a, b in group)
            table[2 * k, dx, dy] += (-1) ** k
    return {key: v for key, v in table.items() if v}


def check():
    s = Screen(5)
    home = addresses(5)

    def mask(origin, r):
        marked = {origin}
        work = [origin]
        for _ in range(r):
            work = list({int(j) for i in work for j in s.across[i]} - marked)
            marked.update(work)
        assert max(marked) < 1024
        return marked

    forecasts = []
    table = terms()
    for parity in (1, 2):
        a = 30 + parity
        for r in range(12, 18):
            residual = Counter()
            for (lag, dx, dy), coeff in table.items():
                centre = home[a + 3 * dx, a + 3 * dy]
                for mark in mask(centre, r - lag):
                    residual[mark] += coeff
            assert not any(residual.values())
            n = len(mask(home[a, a], r))
            assert n == len(residual) == 1 + 3 * r * (r + 1) // 2
            forecasts.append([parity, r, n])
    assert len(table) == 53
    print("Total inputs per prediction:", len(table) - 1)
    print("All coefficients cancel (orientation, radius, marks):", forecasts)
    return dict(terms=[[*k, v] for k, v in table.items()], checks=forecasts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    (HERE / "stencil.json").write_text(json.dumps(check(), indent=2) + "\n")
