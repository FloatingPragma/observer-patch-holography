"""Which winding parity would six calibrated real fringes distinguish?"""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAYOUT = run_path(str(HERE / "layout.py"))
PAIRS = ((0, 1), (2, 4), (3, 6), (5, 7), (8, 10), (9, 11))


def paid_cycle(panel, charts, lane, sense):
    tapes = {
        u: deque(bytes.fromhex(word)) for u, word in panel["runs"][f"{sense}/{lane}"]
    }
    start = 2 * panel["start"] + lane
    u = start
    route = [u // 2]
    while True:
        side = tapes[u].popleft()
        assert 0 <= side < 3
        v = charts[str(u)][0][side]
        incoming = tapes[v].popleft() - 3
        assert 0 <= incoming < 3 and charts[str(v)][1][incoming] == u
        assert (u ^ v) & 1
        if v // 2 == route[0]:
            assert v == start
            return route
        route.append(v // 2)
        u = v


def loop_units(survey, routes, changed):
    field = Counter()
    if changed:
        # At a dual step crossing primal a->b, add twice this signed field.
        # The first two corners lose one unit of Z3 divergence each; the last gains two.
        assert len(set(changed)) == len(changed) == 3
        for source in changed[:2]:
            path = LAYOUT["path"](survey.corners, source, changed[2])
            for a, b in zip(path, path[1:]):
                field[a, b] -= 1
                field[b, a] += 1
    dual = {}
    for (a, b), (u, k) in survey.sides.items():
        v, back = survey.sides[b, a]
        dual[u, v] = (3 + 2 * (k - back) + 2 * field[a, b]) % 6
    assert all((z + dual[v, u]) % 6 == 0 and z % 2 == 1 for (u, v), z in dual.items())
    # Independently check all local curls, including all hexagons.
    local = {}
    for a in survey.corners:
        boundary = survey.contour({a})
        curl = (
            sum(dual[u, v] for u, v in zip(boundary, boundary[1:] + boundary[:1])) % 6
        )
        local[a] = curl if curl <= 2 else curl - 6
        expected = 0 if a not in survey.defects else -1 if a in changed else 1
        assert local[a] == expected
    assert sum(local.values()) == (6 if changed else 12)
    return tuple(sum(dual[u, v] for u, v in zip(q, q[1:] + q[:1])) % 6 for q in routes)


def pair_readings(signs):
    # Zero-offset probability normalized to a matched bright and dark standard.
    return tuple(F(1) if signs[a] != signs[b] else F(1, 4) for a, b in PAIRS)


def survey_levels():
    for level in (1, 2):
        with gzip.open(HERE / f"level{level}.json.gz") as f:
            raw = json.load(f)
        survey = LAYOUT["Survey"](level, raw["drain"])
        tours = survey.pairs()
        panels = [p for p in raw["panels"] if p["kind"] == "pair"]
        assert tuple(tuple(p["vertices"]) for p in panels) == PAIRS
        routes = []
        for p, (pair, q) in zip(panels, tours, strict=True):
            assert p["vertices"] == pair and len(q) % 2 == 0
            for lane in (0, 1):
                assert paid_cycle(p, raw["charts"], lane, 1) == q
                assert paid_cycle(p, raw["charts"], lane, -1) == q[:1] + q[:0:-1]
            routes.append(q)
        base = loop_units(survey, routes, ())
        assert base == (2,) * 6
        for skipped, (a, _) in enumerate(PAIRS):
            b, c = PAIRS[(skipped + 1) % 6]
            altered = loop_units(survey, routes, (a, b, c))
            # The changed but complete observed pair has -2 instead of +2:
            # a calibrated real comparison cannot tell these two phases apart.
            assert altered[skipped] == 0
            assert all(z in (2, 4) for j, z in enumerate(altered) if j != skipped)
        print(
            f"Level {level}: six paid pair contours have even length {[len(q) for q in routes]}."
        )


def analyze():
    parities = defaultdict(set)
    by_mixed = Counter()
    for signs in product((-1, 1), repeat=12):
        total = sum(signs)
        if total % 6:
            continue
        winding = total // 6
        seen = pair_readings(signs)
        mixed = sum(x == 1 for x in seen)
        assert winding % 2 == mixed % 2
        by_mixed[mixed] += 1
        for j in range(6):
            five = seen[:j] + seen[j + 1 :]
            parities[j, five].add(winding % 2)
    assert sum(by_mixed.values()) == 1366
    for (j, five), possible in parities.items():
        assert possible == ({0, 1} if five.count(1) <= 3 else {0})
    return dict(sorted(by_mixed.items()))


def threshold():
    bright, dark = F(7, 10), F(3, 10)
    equal, opposite = (bright + 3 * dark) / 4, bright
    middle = (5 * bright + 3 * dark) / 8
    assert opposite - middle == middle - equal == 3 * (bright - dark) / 8
    # At the threshold both hypotheses, each with the same positive visibility,
    # allow identical records of bright and dark bypass and the direction-average.
    epsilon = 3 * (bright - dark) / 16
    low = (bright, dark, equal)
    high = tuple(x - 2 * epsilon for x in (bright, dark, opposite))
    common = (bright - epsilon, dark - epsilon, equal + epsilon)
    for experiment in (low, high):
        assert all(0 <= x <= 1 for x in experiment)
        assert all(
            abs(x - z) == epsilon for x, z in zip(experiment, common, strict=True)
        )
    assert common[2] == (5 * common[0] + 3 * common[1]) / 8


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    survey_levels()
    print(
        "Globally compatible pentagon assignments by count of opposite pairs:",
        analyze(),
    )
    threshold()
    print("One omitted pair can hide an odd winding. The normalized midpoint is 5/8.")
