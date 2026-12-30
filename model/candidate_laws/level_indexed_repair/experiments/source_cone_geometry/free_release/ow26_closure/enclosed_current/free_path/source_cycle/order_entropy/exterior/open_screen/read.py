"""Verify the one-grant flights, external standard readers and signed variations."""

from collections import Counter, deque
from fractions import Fraction as Q
import gzip
import json
from math import log
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SEEDS = (1477, *range(2026, 2043))


def routing(panel):
    roster = {int(k): v for k, v in panel["roster"].items()}
    sink = panel["sink"]
    assert len({v[3] for v in roster.values()}) == len(roster)
    assert panel["target"] == roster[0][0][1]
    depth = {0: 0}
    todo = deque([0])
    while todo:
        u = todo.popleft()
        for v in roster[u][0]:
            if v in roster and v not in depth:
                depth[v] = depth[u] + 1
                todo.append(v)
    assert depth == {k: r[2] for k, r in roster.items()}
    for u, r in roster.items():
        if depth[u] < max(depth.values()):
            assert all(v in roster or v == sink for v in r[0])
        assert all(u in roster[v][0] for v in r[0] if v in roster)
    return roster


def pay(shot, payer, stock, roster, sink):
    words = {int(u): bytes.fromhex(h) for u, h in shot["words"].items()}
    queues = {h: deque(w) for h, w in words.items()}
    u = payer
    counts = Counter()
    while queues.get(u):
        op = queues[u].popleft()
        assert 0 <= op < 3 and u in stock
        v = roster[u][0][op]
        counts[u, op] += 1
        if v != sink:
            received = queues[v].popleft()
            assert 3 <= received < 6 and roster[v][1][received - 3] == u
        u = v
    assert not any(queues.values()) and shot["loss"] == int(u == sink)
    assert u == sink or u not in stock
    new = stock if u == sink else stock | {u}
    return new, counts, words


def append(a, b):
    return {u: a.get(u, b"") + b.get(u, b"") for u in a.keys() | b.keys()}


def directions(u, w, roster):
    near, senders, *_ = roster[u]
    return [near.index(senders[z - 3]) for z in w if z >= 3]


def turning(d):
    previous = [0, 0, 0]
    val = 0
    for j in d:
        val += previous[(j - 1) % 3] - previous[(j + 1) % 3]
        previous[j] += 1
    return val


def distribution(late, early):
    a, b = Counter(late), Counter(early)
    n = len(late)
    altered = sum(x != y for x, y in zip(late, early, strict=True))
    tv = sum(abs(a[k] - b[k]) for k in a.keys() | b.keys()) // 2
    # At q=1/3, exp(n * dH/dq) = product of (2a+b)^(a-b).
    exp = Q(1)
    for v in a.keys() | b.keys():
        exp *= Q(2 * a[v] + b[v]) ** (a[v] - b[v])
    return dict(changed=altered, tv=Q(tv, n), exp=exp)


def measure(panel, roster, seed, width):
    phases = panel["panels"][str(seed)][str(width)]
    target, sink = panel["target"], panel["sink"]
    stock = {u for u, row in roster.items() if row[2] <= width}
    past = {}
    center = []
    inner = []
    maxd = max(v[2] for v in roster.values())
    shells = {
        d: sorted(h for h, v in roster.items() if v[2] == d and h != target)
        for d in range(1, maxd + 1)
    }
    outcomes = {d: [] for d in shells}
    witnesses = {}
    for i, trial in enumerate(phases):
        center.append(sum(z < 3 for z in past.get(0, b"")))
        data = []
        for arm, first, last in (("late", target, 0), ("early", 0, target)):
            before, after = trial[arm]
            mid, c0, w0 = pay(before, first, stock, roster, sink)
            final, c1, w1 = pay(after, last, mid, roster, sink)
            if first == 0:
                next_stock = mid
                next_past = append(past, w0)
            words = append(append(past, w0), w1)
            for u, w in words.items():
                out = [z for z in w if z < 3]
                assert all((a + 1) % 3 == b for a, b in zip(out, out[1:]))
            probe = (w1 if first == 0 else w0)[target]
            assert probe and probe[0] < 3
            data.append((words, probe[0], final, c0 + c1))
        assert data[0][2:] == data[1][2:]
        inner.append((data[0][1], data[1][1]))
        for d, sites in shells.items():
            obs = []
            for words, *_ in data:
                w = tuple(words.get(u, b"") for u in sites)
                inc = tuple(
                    tuple(directions(u, seq, roster))
                    for u, seq in zip(sites, w, strict=True)
                )
                obs.append((w, inc, sum(turning(k) for k in inc)))
            old, new = obs
            assert [Counter(v) for v in old[1]] == [Counter(v) for v in new[1]]
            for u, x, y, di, dj in zip(
                sites, old[0], new[0], old[1], new[1], strict=True
            ):
                if x != y:
                    assert di != dj and len(set(di)) >= 2
                    witnesses.setdefault(d, []).append((i, u, di, dj))
            outcomes[d].append((old, new))
        past, stock = next_past, next_stock
    assert len(phases) == len(set(center)) == 6
    im = distribution(*zip(*inner, strict=True))
    results = {}
    for d, rows in outcomes.items():
        late, early = zip(*rows, strict=True)
        result = distribution([x[0] for x in late], [x[0] for x in early])
        result["turn"] = Q(sum(b[2] - a[2] for a, b in rows), 6)
        results[d] = result
    return im, results, witnesses


def main(args):
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(data) == {"2", "202"}
    if args and (len(args) != 3 or not all(v.isdigit() for v in args)):
        raise SystemExit("Specify LEVEL SEED R to inspect one opening.")
    selected = tuple(map(int, args)) if args else None
    totals = {}
    tested = {}
    for level, panel in data.items():
        r = routing(panel)
        assert set(map(int, panel["panels"])) == set(SEEDS)
        for seed in SEEDS:
            for width in (1, 2, 3):
                im, rows, sensors = measure(panel, r, seed, width)
                tested[int(level), seed, width] = im, rows, sensors
                for d, row in rows.items():
                    key = int(level), width, d
                    t = totals.setdefault(key, Counter())
                    t.update(
                        dict(
                            cases=6,
                            changed=row["changed"],
                            panels=int(bool(row["changed"])),
                            tv=int(bool(row["tv"])),
                            entropy=int(row["exp"] != 1),
                            turn=int(row["turn"] != 0),
                        )
                    )
                    if selected == (int(level), seed, width):
                        print(
                            f"{key[0]}/{seed} R={width} shell {d}: interior m={im['changed']}/6 and first-door marginal TV={im['tv']}, boundary {row}, dH={log(row['exp']) / 6:.8f}, witnesses {sensors.get(d, [])}"
                        )
    for k, t in sorted(totals.items()):
        if k[-1] <= 4 or t["changed"]:
            print(k, dict(t))
    # Two independent held preparations with the same interior slope and
    # opposite response of the identical signed exterior instrument.
    for seed, u, phase, seq0, seq1, turn in (
        (2031, 25, 1, (0, 1), (1, 0), Q(-1, 3)),
        (2035, 29, 2, (2, 1), (1, 2), Q(1, 3)),
    ):
        im, rows, sensors = tested[202, seed, 2]
        assert im["changed"] == 3 and im["tv"] == 0
        assert rows[3] == dict(changed=1, tv=Q(1, 6), exp=Q(2), turn=turn)
        assert sensors[3] == [(phase, u, seq0, seq1)] and rows[2]["changed"] == 0
    for level in (2, 202):
        for seed in SEEDS:
            im, rows, _ = tested[level, seed, 1]
            assert im["changed"] > 0 and all(z["changed"] == 0 for z in rows.values())
    assert all(t["changed"] == 0 for (_, _, d), t in totals.items() if d >= 4)
    for level, width, two, three in (
        (2, 1, 0, 0),
        (202, 1, 0, 0),
        (2, 2, 1, 1),
        (202, 2, 1, 6),
        (2, 3, 11, 3),
        (202, 3, 12, 6),
    ):
        assert [totals[level, width, d]["changed"] for d in (2, 3)] == [two, three]
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main(sys.argv[1:])
