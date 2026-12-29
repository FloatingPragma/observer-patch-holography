"""Reconstruct signed occupations, possible work trajectories and the Y winding."""

from collections import Counter
from itertools import combinations, pairwise
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
RET = runpy.run_path(str(HERE.parents[2] / "joint/exit_charge/return_clock/read.py"))
BASE = RET["PRIOR"]


def edge(entries, roster):
    assert len(entries) == 2 and all(len(raw) == 2 for raw in entries.values())
    ((u, word),) = [
        (int(u), int(raw, 16)) for u, raw in entries.items() if int(raw, 16) % 8 < 3
    ]
    v = roster[str(u)][0][word % 8]
    receipt = int(entries[str(v)], 16)
    assert 3 <= receipt % 8 < 6 and roster[str(v)][1][receipt % 8 - 3] == u
    assert receipt // 8 == word // 8
    return u, v, word // 8


def winding(track, cycle):
    steps = [(cycle.index(v) - cycle.index(u)) % 6 for u, v in pairwise(track)]
    assert all(d in (1, 5) for d in steps)
    travel = sum(1 if x == 1 else -1 for x in steps)
    assert not travel % 6
    return travel // 6


def main():
    data = BASE["load"](HERE / "books.json.gz")
    ring, rim = data["ring"], data["rim"]
    sites = ring + rim
    weights = dict(zip(sites, RET["effective_meter"](sites), strict=True))
    assert len(data["groups"]) == 2
    for group in data["groups"]:
        roster, cases = group["roster"], group["cases"]
        for i in (1, 4):
            a, c, t = ring[i - 1 : i + 2]
            d = rim[i]
            star = {a, c, t, d}
            s = weights[c]
            assert s != 0 and all(weights[j] == s for j in star)
            forms = {u: (0, 0, 0) for u in rim}
            for u in ring:
                terms = [0]
                for v in roster[str(u)][0]:
                    terms.append(terms[-1] + weights[u] - weights[v])
                assert terms[-1] == 0
                forms[u] = terms[:-1]
            origin = (a, t)
            tracks, words, final, results = {}, {}, {}, {}
            for name in ("exchange", "direct", "collision"):
                plain = cases[f"{i}/0/{name}"]
                marked = cases[f"{i}/1/{name}"]
                assert plain["grants"] == marked["grants"] == [a, t]
                traffic, credits = Counter(), Counter()
                cold = BASE["PRICES"](plain["cold"], roster, traffic, credits)
                assert all(
                    cold[u][0] == int(u in ring or u in (rim[1], rim[4])) for u in sites
                )
                possibilities = {origin}
                occup = Counter(origin)
                spaces = [frozenset(origin)]
                tape, bits = {}, []

                def compare(panel):
                    measured = BASE["PRICES"](panel, roster, traffic, credits)
                    for u in sites:
                        n, h = measured[u]
                        n0, h0 = cold[u]
                        assert n - n0 == occup[u]
                        turn = forms[u][h] - forms[u][h0]
                        assert weights[u] * (n - n0) + turn == s * occup[u]

                compare(plain["admission"])
                for x, y in zip(plain["cuts"], marked["cuts"], strict=True):
                    u, v, tag = edge(x["entries"], roster)
                    mu, mv, bit = edge(y["entries"], roster)
                    assert (mu, mv) == (u, v) and tag == 0
                    assert u in star and v in star and ((u == c) != (v == c))
                    for j, w in x["entries"].items():
                        tape[int(j)] = tape.get(int(j), "") + w
                    if v == d:
                        bits.append(bit)
                    possibilities = {
                        tuple(v if k == which else at for k, at in enumerate(loc))
                        for loc in possibilities
                        for which, payer in enumerate(loc)
                        if payer == u
                    }
                    assert possibilities and occup[u] >= 1
                    occup[u] -= 1
                    occup[v] += 1
                    traffic[u, v] += 1
                    credits[v] += 1
                    compare(x["panel"])
                    spaces.append(frozenset(u for u, n in occup.items() if n))
                assert traffic == Counter(
                    (u, v) for j in (a, t, d) for u, v in ((c, j), (j, c))
                )
                assert credits == Counter(
                    {a: 1, t: 1, d: 1, c: 3}
                ) and occup == Counter(origin)
                assert bits == [int(name != "direct")]
                assert len(spaces) == 7 and (
                    all(len(z) == 2 for z in spaces) == (name != "collision")
                )
                tracks[name], words[name], results[name] = spaces, tape, possibilities
                final[name] = plain["cuts"][-1]["panel"], plain["future"]
            assert results == {
                "exchange": {(t, a)},
                "direct": {origin},
                "collision": {origin, (t, a)},
            }
            assert {u for u in star if words["exchange"][u] != words["direct"][u]} == {
                c
            }
            assert (
                final["exchange"] == final["direct"] == final["collision"]
                and final["direct"][1]
            )
            cycle = tracks["exchange"][:-1]
            assert set(cycle) == {frozenset(j) for j in combinations(star, 2)}
            for j, pos in enumerate(cycle):
                nxt = {
                    pos - {u} | {v}
                    for u in pos
                    for v in star - pos
                    if (u == c) != (v == c)
                }
                assert nxt == {cycle[(j - 1) % 6], cycle[(j + 1) % 6]}
            assert (
                winding(tracks["exchange"], cycle) == 1
                and winding(tracks["direct"], cycle) == 0
            )
            print(
                c,
                "each extra",
                s,
                "exchange/direct windings 1/0; collision has both pairings",
            )


if __name__ == "__main__":
    main()
