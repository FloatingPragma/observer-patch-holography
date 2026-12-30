"""Price each original contact from the signed survey books and bound the route ratio."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from math import isqrt
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
PI = next(p for p in HERE.parents if p.name == "particle_identification")
G = run_path(str(PI / "levels.py"))
R = run_path(str(HERE.parent / "read.py"))
COAST = tuple(R["SCIENCE"][3:])


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


@cache
def physical(u, k):
    dest, _ = G["door"](202, u, k)
    return dest, G["drains"](202, dest)


def counters(panel, row, cut, date=9):
    near = {}
    issues = {}
    sent = defaultdict(list)
    heard = defaultdict(list)
    for key, (ports, inlets, hand) in panel["charts"].items():
        u = int(key)
        near[u] = ports
        issues[u] = 0
        for k, d in enumerate(ports):
            assert d is None or d == physical(u, k)[0]
        for byte in bytes.fromhex(row["words"][key]):
            label, op = divmod(byte, 8)
            if op < 3:
                assert hand == op
                sent[u, ports[op]].append(label)
                hand = (hand + 1) % 3
                issues[u] += 1
            else:
                assert op < 6
                heard[inlets[op - 3], u].append(label)
    # Every physical inlet and outlet of every priced station is in scope.
    for u in COAST:
        for peer in near[u]:
            assert peer is not None and peer in issues
            assert sent[peer, u] == heard[peer, u] and sent[u, peer] == heard[u, peer]
    assert row["manual"] == 3 * (32 - 2 * date) + int(row["extra"])
    loss = [0, 0]
    seen = set()
    for site, door, n in row["leaks"]:
        assert (site, door) not in seen and n > 0
        seen.add((site, door))
        target, collector = physical(site, door)
        loss[int(not collector)] += n
    if cut:
        assert row["jobs"] == 50 and sum(loss) == 0
    return issues, loss


def path_bounds(nums):
    scale = 10**10
    roots = [isqrt(q * scale**2) for q in nums]
    a = Fraction(sum(roots), scale)
    b = a + Fraction(sum(n * n != q * scale**2 for n, q in zip(roots, nums)), scale)
    return a, b


def main():
    archive = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    results = {}
    for case, arms in archive.items():
        width, sense = case.split("/")
        panels = {}
        for arm in ("direct", "mirror"):
            data = arms[arm]
            panels[arm] = {}
            original = old[f"{sense}/{arm}/clock"]
            blank = data["panel"]["blank"]
            assert data["cut_W"] == data["prefix"][str(COAST[-1])]
            for key, book in blank["words"].items():
                assert data["prefix"].get(key, "") + book == original["pages"].get(
                    key, ""
                )
            base, loss = counters(data, blank, True)
            for n in (24, 96, 192):
                count = {}
                losses = []
                for u in COAST:
                    count[u], leak = counters(
                        data, data["panel"][str(n)][str(u)], False
                    )
                    losses.append(leak)
                    for v in COAST:
                        count[u][v] -= base[v]

                def num(a, b):
                    q = count[a][a] + count[b][b] - count[a][b] - count[b][a]
                    assert q > 0
                    return q

                nums = [num(i, j) for i, j in zip(COAST, COAST[1:])]
                chart = [num(COAST[0], COAST[-1]), num(COAST[0], COAST[-2]), nums]
                panels[arm][n] = chart
                print(
                    case,
                    arm,
                    n,
                    chart,
                    "boundary",
                    *[(min(col), max(col)) for col in zip(*losses)],
                )
        for n in (24, 96, 192):
            d = panels["direct"][n][2]
            r = panels["mirror"][n][2]
            ranges = {}
            for scope, stop in (("V-W", len(d)), ("V-S", len(d) - 1)):
                dlo, dhi = path_bounds(d[:stop])
                rlo, rhi = path_bounds(r[:stop])
                ranges[scope] = (dlo / rhi, dhi / rlo)
                a, b = ranges[scope]
                print(case, n, scope, "direct/reflected", float(a), float(b))
            results[case, n] = panels["direct"][n], panels["mirror"][n], ranges
        print(case, "differing opening hands", arms["different_hands"])
    for case in archive:
        assert archive[case]["different_hands"] == [32676889]
        d, r, _ = results[case, 192]
        width, sense = case.split("/")
        assert d[2] == r[2]
        expected_edges = {
            "8": [382, 383, 382, 383, 383, 383, 383, 378, 382],
            "9": [382, 384, 383, 383, 383, 381, 380, 379, 381],
        }
        expected_chords = {"8": (380, 379, 571, 571), "9": (382, 381, 572, 571)}
        assert d[2] == expected_edges[width]
        assert (d[0], r[0], d[1], r[1]) == expected_chords[width]
        for dose in (24, 96, 192):
            assert results[case, dose][2]["V-W"][1] < Fraction(1000586, 1000000)
        assert results[case, 96][2]["V-W"][1] < Fraction(1000586, 1000000)
    for n in (24, 96, 192):
        for width in ("8", "9"):
            assert results[f"{width}/1", n] == results[f"{width}/-1", n]
    return results


if __name__ == "__main__":
    assert __debug__
    main()
