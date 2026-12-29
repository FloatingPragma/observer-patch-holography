"""Check passive capture against both ticket ends, independent prices and original releases."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
PANEL = run_path(str(HERE.parents[5] / "charge/transfer/check.py"))["panel"]
R, H, P, G, X, W = 33363974, 33363971, 33360900, 33360903, 33360898, 33360921
SPARE = 33360908
A, B = 33360896, 32674305
EXPECTED = {
    "quiet": [[]],
    "a": [[A]],
    "b": [[B, B]],
    "ab": [[A], [B, B]],
    "ba": [[B, B], [A]],
    "AB": [[A, A], [B, B]],
    "BA": [[B, B], [A, A]],
    "place": [[R, 32674310], [G]],
}
BRIDGE = set(zip((R, H, P, G, X), (H, P, G, X, W)))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def parse(raw, roster):
    local = defaultdict(list)
    sends = Counter()
    gets = Counter()
    for key, tape in raw.items():
        u = int(key)
        for k in bytes.fromhex(tape):
            assert 0 <= k < 6
            if k < 3:
                v = roster[key][0][k]
                sends[u, v] += 1
                local[u].append((u, v))
            else:
                v = roster[key][1][k - 3]
                gets[v, u] += 1
                local[u].append((v, u))
    assert sends == gets
    return dict(local), sends


def examine(opening, roster, original, old_roster):
    cold = PANEL(opening["cold"], roster, Counter(), Counter())
    assert set(opening["rows"]) == set(EXPECTED)
    ends = {}
    for name, rows in opening["rows"].items():
        traffic, credits, stages, states = Counter(), Counter(), [], [cold]
        assert [r[0] for r in rows] == EXPECTED[name]
        for i, (grants, tape, panel) in enumerate(rows):
            local, flux = parse(tape, roster)
            assert set(local) <= set(cold)
            before = states[-1]
            after = {u: (n + grants.count(u), h) for u, (n, h) in before.items()}
            for u, events in local.items():
                n, h = after[u]
                for a, b in events:
                    if a == u:
                        assert n >= 2 and roster[str(u)][0][h] == b
                        n, h = n - 1, (h + 1) % 3
                    else:
                        assert b == u
                        n += 1
                        credits[u] += 1
                after[u] = n, h
            traffic.update(flux)
            assert all(n in (0, 1) for n, _ in after.values())
            assert after == PANEL(panel, roster, traffic, credits)
            states.append(after)
            stages.append(local)
            if name in ("AB", "BA"):
                old = defaultdict(str)
                for cut in original[name][i]["cuts"]:
                    for key, raw in cut["entries"].items():
                        old[key] += raw
                inner = {
                    u: inner
                    for u, es in local.items()
                    if (inner := [e for e in es if e not in BRIDGE])
                }
                assert inner == parse(old, old_roster)[0]
        ends[name] = states, stages, traffic
    return cold, ends


def main():
    data = load(HERE / "books.json.gz")
    original = load(HERE.parent / "books.json.gz")
    ring = original["ring"]
    assert ring[3:5] == [A, B] and original["rim"][2:5] == [R, G, 32674310]
    for group, old in zip(data, original["groups"], strict=True):
        assert set(group["openings"]) == {"open", "blocked"}
        assert len(data) == 2
        for mode, opening in group["openings"].items():
            cold, e = examine(opening, group["roster"], old["cases"], old["roster"])
            blocked = mode == "blocked"
            installed = set(ring) | {R, P, X, SPARE if blocked else H}
            assert {u for u, (n, _) in cold.items() if n == 1} == installed
            assert len(cold) == 17 and e["quiet"][0][-1] == cold
            for order in ("ab", "ba", "AB", "BA"):
                assert e[order][0][-1] == e[order[::-1]][0][-1]
                assert e[order][2] == e[order[::-1]][2]
            # Set against independently prepared singles in both arrival orders.
            for order in ("ab", "ba"):
                mixed = {
                    u: e[order][0][-1][u][0]
                    - e["a"][0][-1][u][0]
                    - e["b"][0][-1][u][0]
                    + cold[u][0]
                    for u in cold
                }
                assert {u: n for u, n in mixed.items() if n} == (
                    {} if blocked else {G: -1, W: 1}
                )
            for name in ("a", "b", "ab", "ba", "AB", "BA", "place"):
                legs = e[name][2]
                assert legs[X, W] == legs[G, X]
                assert legs[X, W] == int(not blocked and name not in ("a", "b"))
            if not blocked:
                for name, sources in (
                    ("ab", (A, P)),
                    ("ba", (P, A)),
                    ("AB", (A, P)),
                    ("BA", (P, A)),
                ):
                    log = [edge for stage in e[name][1] for edge in stage.get(G, [])]
                    assert log == [(sources[0], G), (sources[1], G), (G, X)]
                for name in ("AB", "BA"):
                    assert [stage.get(W, []) for stage in e[name][1]] == (
                        [[(X, W)], []] if name == "AB" else [[], [(X, W)]]
                    )
                for u in (G, X, W):
                    assert e["place"][0][-1][u] == e["ba"][0][-1][u]
                assert [e[k][0][-1][W][0] for k in ("quiet", "a", "b", "ab")] == [
                    0,
                    0,
                    0,
                    1,
                ]
                assert [e[k][0][-1][G][0] for k in ("quiet", "a", "b", "ab")] == [
                    0,
                    1,
                    1,
                    1,
                ]
    print(
        "33360921 receives once only with both inputs. Mixed work +1 there, −1 at 33360903."
    )
    print(
        "Blocked control: zero mixed work everywhere. Complete AB and BA: identical final prices and link counts, different receipt order."
    )


if __name__ == "__main__":
    assert __debug__
    main()
