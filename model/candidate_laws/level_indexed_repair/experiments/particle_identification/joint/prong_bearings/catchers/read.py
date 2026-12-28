"""Read the two tracks, terminal coincidence, and six reciprocal contact ranges."""

from collections import Counter
from fractions import Fraction
import gzip
from itertools import combinations, permutations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE.parent / "read.py"))
read_books = prior["prior"]["read_books"]
U, F, W, P = 32676884, 32676979, 32676887, 32676891
A, B, J, L, R, K = 32676882, 32676894, 32676893, 32674317, 32676889, 32676868
LANDMARKS = (U, J, L, R)


def book(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def check_shot(shot, roster, old):
    held, left, right, gaps = (shot[k] for k in ("held", "left", "right", "gaps"))
    n = 3 * (held + 1)
    assert shot["grants"] == [F] * n + prior["prior"]["PARK"][: 13 - n]
    c = old[f"{held}/1"]
    assert shot["source"] == c["source"] and shot["prep"] == c["prep"]
    assert c["shots"][0]["payer"] == F and shot["hit"] == c["shots"][0]["incident"]
    assert shot["work"][str(U)] == c["work"]
    local, payments = read_books(shot["words"], roster)
    original, _ = read_books(c["shots"][0]["out"], roster)
    for u, events in original.items():
        assert local[u][: len(events)] == events

    # Include upstream side deposits discharged freely during the science readout.
    expected = Counter()
    for u in roster[str(F)][0]:
        if u != U:
            sides = roster[str(u)][0]
            for j in range(1, held + 1):
                expected[u, sides[(sides.index(F) + j) % 3], 0] += 1
    deposits = Counter()
    payers = []
    for i, (door, guide, catcher) in enumerate(((W, A, left), (P, B, right))[:held]):
        expected[U, door, 0] += 1
        expected[door, guide, 0] += 1
        assert local[door] == [("in", U, 0), ("out", guide, 0)]
        if i not in gaps:
            expected[guide, catcher, 0] += 1
            assert local[guide] == [("in", door, 0), ("out", catcher, 0)]
            deposits[catcher] += 1
            if catcher == J:
                payers.append(guide)
        else:
            assert local[guide] == [("in", door, 0)]
    coincidence = deposits[J] == 2
    journal = local.get(J, [])
    assert Counter(journal[: len(payers)]) == Counter(("in", u, 0) for u in payers)
    assert journal[len(payers) :] == ([("out", K, 0)] if coincidence else [])
    assert local.get(K, []) == ([("in", J, 0)] if coincidence else [])
    if coincidence:
        expected[J, K, 0] += 1
        deposits[J] -= 1
        deposits[K] += 1
    assert expected == payments
    for site in (L, R, J, K):
        price = shot["capturePrices"][str(site)]
        assert price["free"] == 0 and price["cost"] == 2 - deposits[site]
        sides = roster[str(site)][0]
        first = sides.index(K) if site == J else 0
        next_door = sides[(first + int(site == J and coincidence)) % 3]
        _, paid = read_books(price["words"], roster)
        assert paid == {(site, next_door, 0): 1}
    return coincidence


def check_surveys(panel):
    roster = panel["roster"]
    ranges = {}
    for survey in panel["surveys"]:
        path = survey["route"]
        u, v = path[0], path[-1]
        assert survey["grant"] == u and (u, v) not in ranges
        local, paid = read_books(survey["words"], roster)
        assert paid == Counter((x, y, 0) for x, y in zip(path, path[1:]))
        for i, station in enumerate(path):
            expected = [("in", path[i - 1], 0)] if i else []
            if i < len(path) - 1:
                expected.append(("out", path[i + 1], 0))
            assert local[station] == expected
        # All working neighbours of every potential shorter-route departure.
        reachable = {u}
        for _ in path[1:]:
            assert v not in reachable
            reachable |= {y for x in reachable for y in roster[str(x)][1]}
        assert v in reachable
        ranges[u, v] = len(path) - 1
    assert set(ranges) == set(permutations(LANDMARKS, 2))
    assert all(ranges[u, v] == ranges[v, u] for u, v in ranges)
    assert [ranges[u, v] for u, v in combinations(LANDMARKS, 2)] == [3, 3, 3, 2, 2, 4]
    return ranges


def check_euclidean(ranges):
    weights = dict(zip(LANDMARKS, (-4, -14, 9, 9), strict=True))
    assert sum(weights.values()) == 0
    terms = [
        weights[u] * weights[v] * ranges[u, v] ** 2
        for u, v in combinations(LANDMARKS, 2)
    ]
    positive = sum(x for x in terms if x > 0)
    negative = -sum(x for x in terms if x < 0)
    assert (positive, negative) == (1800, 1656)
    error = Fraction(1, 48)
    assert positive * (1 - error) ** 2 > negative * (1 + error) ** 2
    # U=(0,0), J=(0,3), L/R=(±sqrt(x2), y) match five ranges exactly.
    y = Fraction(7, 3)
    x2 = 9 - y**2
    assert x2 + (3 - y) ** 2 == 4 and 4 * x2 == Fraction(128, 9)
    assert 3**2 < 4 * x2 < 4**2


def main():
    panels, old = book(HERE / "books.json.gz"), book(HERE.parent / "books.json.gz")
    assert len(panels) == len(old) == 2
    for priority, panel in enumerate(panels):
        assert panel["priority"] == priority and set(panel["science"]) == {
            "forward",
            "reverse",
        }
        check_euclidean(check_surveys(panel))
        for shots in panel["science"].values():
            cases = {
                (s["held"], s["left"], s["right"], tuple(s["gaps"])) for s in shots
            }
            expected = {(n, x, y, ()) for n in (1, 2) for x in (L, J) for y in (R, J)}
            expected.update((2, J, J, gap) for gap in ((0,), (1,), (0, 1)))
            assert len(shots) == 11 and cases == expected
            assert (
                sum(check_shot(s, panel["roster"], old[priority]) for s in shots) == 1
            )
    print(
        "44 free releases. Only the two-original preparation with both centre guides intact triggered K."
    )
    print(
        "All 24 directional pilot books give 3,3,3,2,2,4. Euclidean uniform relative error exceeds 1/48."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
