"""Decode both ends, all possible surplus matchings, and independently paid panels."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PAIR = runpy.run_path(str(HERE.parent / "read.py"))
BASE, RET, decode = (PAIR[k] for k in ("BASE", "RET", "decode"))
PATHS = {
    "202012": ([1, 2, 8], [3, 4, 10]),
    "222212": ([1, 0, 5, 4, 10], [3, 2, 8]),
    "222012": ([1, 0, 5, 4, 3, 9], [3, 4, 10]),
    "222112": ([1, 0, 5, 4, 10], [3, 9]),
}


def match(opening, cuts, sites, roster):
    """Enumerate the work destinations when a common payer offers two issues."""
    ring = sites[:6]
    src = ring[2]
    assert cuts[0][str(src)] == "0200"
    first = (ring[1], ring[3])
    assert decode(cuts[0], roster)[0] == Counter((src, u) for u in first)
    positions = {first}
    history = [positions]
    hands = dict(zip(ring, map(int, opening), strict=True))
    hands[src] = 1
    for entries in cuts[1:]:
        traffic, _ = decode(entries, roster)
        issues = defaultdict(list)
        for u, words in entries.items():
            for door in bytes.fromhex(words):
                if door < 3:
                    site = int(u)
                    assert site in ring and door == hands[site]
                    hands[site] = (door + 1) % 3
                    issues[site].append(roster[u][0][door])
        assert traffic == Counter((u, v) for u, paid in issues.items() for v in paid)
        following = set()
        for left, right in positions:
            assert Counter(u for u in (left, right) if u in ring) == {
                u: len(paid) for u, paid in issues.items()
            }
            if left == right:
                assert left in ring
                following.update(permutations(issues[left]))
            else:
                following.add(
                    (issues.get(left, [left])[0], issues.get(right, [right])[0])
                )
        positions = following
        assert positions and all(v in sites for pair in positions for v in pair)
        history.append(positions)
    assert all(a != b and a not in ring and b not in ring for a, b in positions)
    return history


def ending(row):
    return row["cuts"][-1]["panel"] if row["cuts"] else row["admission"]


def panel_checks(key, cases, survey, sites, roster, weights):
    ring, rim = sites[:6], sites[6:]
    assert set(cases) == {"pair", "blank", "first", "second", "entries", "catchers"}
    readings = {
        name: BASE["track"](r, roster, sites, weights)[0] for name, r in cases.items()
    }
    blanks = readings["blank"]
    assert blanks == [({}, {})]
    cold = BASE["PRICES"](cases["pair"]["cold"], roster, Counter(), Counter())
    assert [cold[u][1] for u in ring] == list(map(int, key))
    assert all(cold[u] == (0, 0) for u in rim)
    assert all(cases[n]["cold"] == cases["blank"]["cold"] for n in ("pair", "catchers"))
    preset = BASE["PRICES"](cases["entries"]["cold"], roster, Counter(), Counter())
    assert preset == {**cold, ring[2]: (1, 1)}
    assert all(
        cases[n]["cold"] == cases["entries"]["cold"] for n in ("first", "second")
    )
    assert cases["pair"]["grants"] == [ring[2]] * 2
    assert cases["entries"]["grants"] == [ring[1], ring[3]]
    assert cases["first"]["grants"] == [ring[1]] and cases["second"]["grants"] == [
        ring[3]
    ]
    assert [cut["entries"] for cut in cases["pair"]["cuts"]] == survey
    assert [cut["entries"] for cut in cases["entries"]["cuts"]] == survey[1:]
    assert readings["pair"][1] == (
        {ring[2]: F(2, 3), ring[1]: F(1, 3), ring[3]: -F(1, 3)},
        {ring[1]: 1, ring[3]: 1},
    )
    left, right = PATHS[key]
    history = match(key, survey, sites, roster)
    for step, (states, (_, work)) in enumerate(
        zip(history, readings["pair"][1:], strict=True)
    ):
        pair = tuple(sites[path[min(step, len(path) - 1)]] for path in (left, right))
        assert (
            states == {pair} and pair[0] != pair[1] and work == dict.fromkeys(pair, 1)
        )
    assert len(history) == max(len(left), len(right))
    terminals = (sites[left[-1]], sites[right[-1]])
    assert set(cases["catchers"]["grants"]) == set(terminals)
    for name in ("pair", "entries", "catchers"):
        row = cases[name]
        savings = BASE["terminal_savings"](row["cold"], ending(row), rim)
        assert savings == [(1, 1, 1) if u in terminals else (0, 0, 0) for u in rim]
    selected = {
        u: F(sum(x == 1 for x in tags), 3)
        for u, tags in zip(rim, BASE["TASKS"], strict=True)
    }
    final = readings["pair"][-1][0]
    wake = {sites.index(u): v for u, v in final.items() if u in ring}
    assert all(final[u] == weights[sites.index(u)] for u in terminals)
    assert (
        wake
        == {
            "202012": {},
            "222212": {0: F(2, 3), 3: -F(2, 3)},
            "222012": dict.fromkeys((0, 2, 3), F(2, 3)),
            "222112": dict.fromkeys((0, 2, 3), F(2, 3)),
        }[key]
    )
    solo = []
    for n in ("first", "second"):
        (_, work) = readings[n][-1]
        [(target, units)] = work.items()
        assert target in rim and units == 1
        solo.append(sites.index(target))
    assert tuple(solo) == ((10, 10) if key == "222012" else (left[-1], right[-1]))
    return tuple(selected[u] for u in terminals)


def main():
    data = BASE["load"](HERE / "books.json.gz")
    sites = data["ring"] + data["rim"]
    weights = RET["effective_meter"](sites)
    assert len(data["groups"]) == 2 and sites[2] == 33363969
    expected = {
        "".join(map(str, (*h[:2], 2, *h[2:]))) for h in product(range(3), repeat=5)
    }
    for group in data["groups"]:
        roster, survey, cases = (group[k] for k in ("roster", "survey", "cases"))
        assert set(survey) == expected and set(cases) == set(PATHS)
        outcomes = [match(k, cuts, sites, roster)[-1] for k, cuts in survey.items()]
        original = (sites[7], sites[10])
        assert sum(original in options for options in outcomes) == 12
        assert all(original[::-1] not in options for options in outcomes)
        assert all(options == {original} for options in outcomes if original in options)
        fixed = {
            k: panel_checks(k, cases[k], survey[k], sites, roster, weights)
            for k in PATHS
        }
        early = [PAIR["local_words"](cases[k]["pair"]) for k in ("222012", "222112")]
        assert early[0][str(sites[2])] == early[1][str(sites[2])] == "0200"
        for index in (1, 0, 5):
            u = str(sites[index])
            assert early[0][u] == early[1][u] and len(bytes.fromhex(early[0][u])) == 2
        assert fixed == {
            "202012": (1, F(1, 3)),
            "222212": (F(1, 3), 1),
            "222012": (0, F(1, 3)),
            "222112": (F(1, 3), 0),
        }
    print(
        "All 243 guide openings: 12 original assignments, zero reversed at the same two original catchers."
    )
    print(
        "Opposite-sign catchers: same two initial issues; positive-task shares (1,1/3) and (1/3,1), unsigned (1,1)."
    )
    print(
        "Single-door control: no third source issue; shares (0,1/3) and (1/3,0); solo funding reveals guide competition."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
