"""Eliminate the separate clock rates and endpoint delays on the measured 18 links."""

from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
SURVEY = runpy.run_path(str(HERE / "survey.py"))


def reduce_row(row, basis):
    work = list(map(F, row))
    for pivot, other in basis.items():
        factor = work[pivot]
        if factor:
            work = [a - factor*b for a, b in zip(work, other, strict=True)]
    return work


def basis_for(rows):
    basis = {}
    for row in rows:
        work = reduce_row(row, basis)
        if any(work):
            pivot = next(j for j, v in enumerate(work) if v)
            basis[pivot] = [v/work[pivot] for v in work]
    return basis


def combine(*terms):
    weights, rows = zip(*terms, strict=True)
    return [sum(c*v for c, v in zip(weights, column, strict=True))
            for column in zip(*rows, strict=True)]


def eliminate(mount, observed):
    """Variables are ten durations s and ten signed differences h=P−Q."""
    origin = mount["origin"]
    arms = mount["arms"]
    sites = [origin] + [v for row in arms for v in row]
    s = {u: [int(j == i) for j in range(20)] for i, u in enumerate(sites)}
    delta = {}
    for (u, v), gaps in observed.items():
        assert len(gaps) == 3 and len(set(gaps)) == 1
        d = gaps[0]
        assert d == observed[v, u][0]
        diff = combine((1, s[u]), (-1, s[v]))
        delta[u, v] = [d*x for x in diff[:10]] + [-x for x in diff[:10]]
    basis = basis_for(delta.values())
    assert len(basis) == 17

    def forced(*terms):
        return not any(reduce_row(combine(*terms), basis))

    o, r = s[origin], s[arms[0][0]]
    assert not forced((1, o), (-1, r))
    for (a, b, c), (d, e, f) in permutations(arms, 2):
        assert forced((1, s[a]), (-1, r)) and forced((1, s[b]), (-1, r))
        assert forced((1, o), (1, s[c]), (-2, r))

        # In a metric, direct echo minus the sum of echoes on a path
        # is at most zero. Interior endpoint costs are nonnegative.
        def excess(path):
            def leg(u, v):
                return observed[u, v][0], s[u]
            return combine(leg(path[0], path[-1]),
                           *((-n, x) for n, x in map(leg, path[:-1], path[1:])))

        # 3(o-r) ≤ 0 and 2(r-o) ≤ 0. No incident flight speed is used.
        assert forced((1, excess([origin, c, a, b])), (-3, o), (3, r))
        assert forced((1, excess([a, c, origin, e])), (-2, r), (2, o))

        # Verify the four-link differences used for the error analysis.
        assert combine((1, delta[a, e]), (-1, delta[a, b]),
                       (-1, delta[origin, e]), (1, delta[origin, b])) == combine(
                           (8, s[a]), (-4, s[b]), (-4, s[e]))
        assert combine((1, delta[origin, b]), (-1, delta[origin, c]),
                       (-1, delta[a, b]), (1, delta[a, c])) == combine(
                           (2, o), (2, s[c]), (-4, s[b]))

    # A common duration with no delays and the graph metric is feasible.
    assert all(not sum(row[:10]) for row in delta.values())
    return len(basis)


def error_bound():
    # Normalise the mean duration at the three A stations to one.
    err = F(1, 20)
    mean_radius_cap = 4 + F(19, 2)*err
    radius_cap_deviation = F(28, 3)*err
    lower = (8 - 2*err)**2
    upper = 3*(mean_radius_cap**2 + radius_cap_deviation**2)
    assert lower > upper
    return lower, upper


def check():
    ranks = {}
    for key in SURVEY["CASES"]:
        data = SURVEY["BOOKS"]["load"](key)
        book = SURVEY["BOOKS"]["Books"](data)
        total, outcomes, matrix = SURVEY["echoes"](data, book)
        if key == "thin":
            assert any(len(set(gaps)) > 1 for gaps in matrix.values())
            continue
        assert total["matched"] == 108
        ranks[key] = eliminate(data["mounting"], matrix)
    return ranks, error_bound()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
