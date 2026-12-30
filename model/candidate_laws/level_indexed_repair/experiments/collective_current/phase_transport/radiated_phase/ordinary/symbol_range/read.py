"""Inspect complete-screen source-dependent ranges and the two selected paid routes."""

from collections import Counter, deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LEVELS = run_path(str(HERE.parents[4] / "particle_identification/levels.py"))


def chart(u):
    return [LEVELS["door"](5, u, k)[0] for k in range(3)]


def bfs(start, adjacent):
    dist = {start: 0}
    q = deque([start])
    while q:
        u = q.popleft()
        for v in adjacent(u):
            if v not in dist:
                dist[v] = dist[u] + 1
                q.append(v)
    return dist


def track(arm, bit, target, firsts, doors, working, source_cut):
    p = arm["paths"][str(target)]
    source = 0
    arrival = source_cut

    def words(u):
        return bytes.fromhex(arm["books"][str(u)])

    for u, pay, v, take in p:
        assert u == source and pay > arrival and v in working
        us, vs = words(u), words(v)
        op, inc = us[pay - 1], vs[take - 1]
        assert op // 8 == inc // 8 and op // 8 & bit
        assert doors[u][op % 8] == v and op % 8 < 3
        inbound = sorted(z for z in doors[v] if z in working)
        assert inbound[inc % 8 - 3] == u and 3 <= inc % 8 < 6
        assert sum(x % 8 == op % 8 for x in us[:pay]) == sum(
            x % 8 == inc % 8 for x in vs[:take]
        )
        assert firsts[v] == [take, sum(x % 8 >= 3 for x in vs[:take])]
        assert all(not (x // 8 & bit) for x in vs[: take - 1])
        source, arrival = v, take
    assert source == target


def main():
    b = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert b["level"] == 5 and b["seed"] == 87491
    n = 40 * 4**5
    doors = [chart(u) for u in range(n)]
    allowed = {u for u in range(n) if not LEVELS["drains"](5, u)}
    walk = bfs(0, lambda u: (v for v in doors[u] if v in allowed))
    geo = bfs(0, lambda h: (u // 2 for u in doors[2 * h]))
    far = max(geo[u // 2] for u in walk)
    targets = b["targets"]
    assert targets == [min(u for u in walk if geo[u // 2] == d) for d in (96, far)]
    assert len(geo) == n // 2 and b["far"] == far
    arms = b["windows"]
    cuts = b["firsts"]
    assert len(cuts) == n
    raw = {
        s: {int(u): bytes.fromhex(w) for u, w in core["books"].items()}
        for s, core in arms.items()
    }
    assert raw["0"].keys() == raw["8"].keys() == raw["16"].keys()
    for u in raw["0"]:
        base = raw["0"][u]
        x, y = raw["8"][u], raw["16"][u]
        assert len(base) == len(x) == len(y)
        for a, lo, hi in zip(base, x, y, strict=True):
            # Complete compact paid books agree except the controlled mask bit.
            assert a // 8 & 24 == 0
            assert (lo & ~(8 * 8)) == (hi & ~(16 * 8)) == a
            assert bool(lo // 8 & 8) == bool(hi // 8 & 16)
        if u in targets:
            assert cuts[u][0] - 1 == next(
                i for i, (a, z) in enumerate(zip(x, y, strict=True)) if a != z
            )
    opening = arms["0"]["source_cut"]
    src = bytes.fromhex(opening["book"])
    assert all(
        raw[s][0].startswith(src) and arms[s]["source_cut"] == opening for s in raw
    )
    assert list(sorted(x % 8 for x in src if x % 8 < 3)) == [0, 1, 2]
    assert opening["credit"] == sum(x % 8 >= 3 for x in src) > 0
    for target in targets:
        for bit in (8, 16):
            track(arms[str(bit)], bit, target, cuts, doors, allowed, len(src))
        assert arms["8"]["paths"][str(target)] == arms["16"]["paths"][str(target)]
    delta = b["grants"]
    assert len(delta) == n and all(x >= 0 for x in delta)
    late = b["late"]
    local = []
    for bit in (8, 16):
        send = Counter()
        receive = Counter()
        for string, word in late[str(bit)]["books"].items():
            u = int(string)
            data = bytes.fromhex(word)
            if u not in allowed:
                assert not data
            for value in data:
                mask, k = divmod(value, 8)
                assert mask & bit
                if k < 3:
                    v = doors[u][k]
                    send[u, v] += 1
                else:
                    v = sorted(q for q in doors[u] if q in allowed)[k - 3]
                    receive[v, u] += 1
            assert delta[u] == sum(value % 8 >= 3 for value in data)
        assert all(send[u, v] == q for (u, v), q in receive.items())
        assert all(receive[u, v] == q for (u, v), q in send.items() if v in allowed)
        assert sum(receive.values()) == sum(delta)
        extra = set(v for u, v in receive)
        assert extra == {u for u, count in enumerate(delta) if count}
        assert late[str(bit)]["receivers"] == len(extra - {0})
        assert sum(n for (u, v), n in send.items() if v not in allowed) == 1
        local.append(
            {
                u: bytes(w % 8 for w in bytes.fromhex(s))
                for u, s in late[str(bit)]["books"].items()
            }
        )
    assert local[0] == local[1]
    shells = {}
    for d in range(far + 1):
        stations = [u for u in allowed if geo[u // 2] == d and u]
        shells[d] = {
            "eligible": len(stations),
            "early": sum(cuts[u] is not None for u in stations),
            "work_count": sum(delta[u] for u in stations),
            "late": sum(bool(delta[u]) for u in stations),
        }
    assert targets == [10886, 39936] and far == 191
    assert len(allowed) == 40800
    assert {u for u, c in enumerate(cuts) if c is not None} == allowed - {0}
    assert [cuts[u] for u in targets] == [[292, 145], [580, 289]]
    assert [walk[u] for u in targets] == [96, 192]
    for j, u in enumerate(targets):
        assert len(arms["8"]["paths"][str(u)]) == walk[u]
        assert arms["8"]["paths"][str(u)][0] == [0, 9, 7, 7]
        assert arms["8"]["paths"][str(u)][-1][0] == (10881, 35841)[j]
        assert [raw[k][u][cuts[u][0] - 1] for k in ("0", "8", "16")] == [
            0x3B,
            0x7B,
            0xBB,
        ]
    assert delta[0] == 3 and sum(delta) == 356 and len(extra - {0}) == 184
    assert max(geo[u // 2] for u in extra) == 44 and all(delta[u] == 0 for u in targets)
    assert b["ordinary_issues"] == 83561081
    print(
        "source cut",
        opening,
        "held targets and (home distance, working distance, path transfers, own first event/credit):",
        [
            (u, geo[u // 2], walk[u], len(arms["8"]["paths"][str(u)]), cuts[u])
            for u in targets
        ],
    )
    print(
        "eligible",
        len(allowed) - 1,
        "early",
        sum(z["early"] for z in shells.values()),
        "distinct paid extra",
        sum(z["late"] for z in shells.values()),
        "extra receipts",
        sum(delta),
        "farthest one-grant working home",
        max(geo[u // 2] for u in range(n) if delta[u]),
    )
    print({k: shells[k] for k in (1, 8, 16, 32, 48, 64, 96, 128, 160, far)})
    return shells


if __name__ == "__main__":
    assert __debug__
    main()
