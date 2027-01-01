"""Fixed-receipt B gate and retained phase. No call to the native engine."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path
from gzip import decompress
import json

HERE = Path(__file__).resolve().parent
DIGEST = "b5b63f74efb0215a0947253f6e0fb7fe57354f90c69b04f99f0a27b097653a3f"
PROBES = (61, 85, 109)
T = bytes(range(3))


def p_read(word, incoming, h, f, t):
    """Only the local P receipts including the reference count through 36."""
    groups = word.split(T)[1 : t + 4]
    assert len(groups) == t + 3
    assert all(3 + incoming.index(h) in group for group in groups)
    series = [int(3 + incoming.index(f) in group) for group in groups]

    def lag(j):
        win = series[j - 1 : j + 3]
        assert sum(win) == 3
        return win.index(0)

    r = lag(t)
    memory = lag(t - 24)
    k = r or memory or 1 + (sum(series[:36]) // 3) % 3
    return r, k


def verify(lab, chart, q, mode):
    """Replay every payment, dose and Y mark independently from the opening."""
    p, h, d, s, x, f, y = sites = lab["sites"]
    run = lab["runs"][f"{q}.{mode}"]
    extended = mode in ("AAA", "AAI", "AIA")
    final = 138 if extended else 114
    stock = Counter({u: 321 if u in (p, h, d) else 1 for u in sites})
    stock[f] += q
    hand, counts, clock = Counter(), Counter(), Counter()
    logs = defaultdict(bytearray)
    known = {y: Counter(), h: Counter()}
    marks = {y: [], h: []}
    doses = []
    lane = idle = 0
    while idle < 2:
        pending = defaultdict(list)
        paid = False
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                paid = True
                k = hand[u]
                logs[u].append(k)
                hand[u] = (k + 1) % 3
                stock[u] -= 1
                v = chart[u][0][k]
                if v < 0:
                    stock[v] += 1
                else:
                    assert v % 2 != lane
                    pending[v].append(chart[v][1].index(u))
        for v, slots in pending.items():
            assert len(set(slots)) == len(slots)
            for i in sorted(slots):
                u = chart[v][1][i]
                stock[v] += 1
                counts[v] += 1
                logs[v].append(3 + i)
                for reader in (y, h):
                    seen = known[reader]
                    seen[v] = counts[v] if v == reader else max(seen[v], seen[u])
                    if v in marks and v != reader:
                        marks[v].append(seen[v])
                if (u, v) in ((p, h), (h, p), (p, f)):
                    clock[v] += 1
        if lane == f % 2 and clock[f] <= final:
            t = clock[f]
            assert t == clock[h] == clock[p] and logs[f][-1] < 3
            if t in (66, 90) or (extended and t == 114):
                idle_command = mode == "idle" or (extended and mode[len(doses)] == "I")
                r, k = p_read(logs[p], chart[p][1], h, f, t - 5)
                g = r or 4 - k
                # 4-g equivalent forward steps as needed. The middle step
                # uses Y on a miss, F otherwise. Idle always splits equally.
                leaf = (
                    2
                    if idle_command
                    else (4 if not r and k == 2 else (-g) % 4 if g != 2 else 0)
                )
                stock[f] += 4 - leaf
                stock[y] += leaf
                doses.append(leaf)
            elif extended and t == 138:
                assert len(doses) == 3
                stock[f] += sum(doses)
                stock[y] += 12 - sum(doses)
        idle = 0 if paid else idle + 1
        lane = 1 - lane
    assert clock[p] >= final
    if extended:
        assert len(doses) == 3 and doses == run["doses"]
    else:
        assert len(doses) == 2 and sum(doses) == 4
    assert run["marks"] == [marks[y], marks[h]]
    assert run["words"] == {str(u): w.hex() for u, w in logs.items()}
    assert stock[-1] == run["loss"] and all(stock[u] == 1 for u in stock if u >= 0)
    return counts.total(), doses


def observe(lab, chart, q, mode, probes=PROBES):
    p, h, d, s, x, f, y = lab["sites"]
    run = lab["runs"][f"{q}.{mode}"]
    pword, hword = [bytes.fromhex(run["words"][str(u)]) for u in (p, h)]
    reports = [
        n
        for op, n in zip((v for v in hword if v >= 3), run["marks"][1], strict=True)
        if op == 3 + chart[h][1].index(p)
    ]
    out = []
    for t in probes:
        r, k = p_read(pword, chart[p][1], h, f, t)
        changes = [int(reports[j - 1] > reports[j - 2]) for j in range(t, t + 4)]
        assert sum(changes) == 1
        c = changes.index(1)
        assert k in (1, 2, 3) and r in (0, k)
        out.append((int(r > 0), k, (c - r) % 4))
    return out


def check():
    raw = decompress((HERE / "fixed-books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    labs = json.loads(raw)
    assert [lab["sites"][0] for lab in labs] == [662994, 1728332]
    total = 0
    for lab in labs:
        p = lab["sites"][0]
        chart = {int(u): row for u, row in lab["chart"].items()}
        dset = {2, 3} if p == 662994 else {2, 0}
        assert set(lab["runs"]) == {
            f"{q}.{m}" for q, m in product(range(24), ("on", "idle"))
        }
        weights = Counter()
        dose = Counter()
        paired = Counter()
        edges = Counter()
        for q in range(24):
            initial = None
            for mode in ("on", "idle"):
                n, u = verify(lab, chart, q, mode)
                total += n
                a, b, c = observe(lab, chart, q, mode)
                assert a == c
                for j, (before, after) in enumerate(((a, b), (b, c))):
                    # A unit at F advances one eighth and a unit at Y three.
                    # The fast cycle advances by two eighths per ordinary intake.
                    r0 = before[0] * before[1]
                    r1 = after[0] * after[1]
                    assert r1 == (r0 - (4 + 2 * u[j]) // 2) % 4
                if mode == "on":
                    assert b == (1 - a[0], *a[1:])
                    weights[a] += 1

                    def answer(label):
                        bit, pos, diff = label
                        return str(bit) + str(int((pos * bit + diff) % 4 != 0))

                    edges[answer(a), answer(b)] += 1
                    dose[u[0]] += 1
                else:
                    assert a == b == initial
                initial = a
                # This comparison uses only H's reports at the fixed contacts.
                marks = lab["runs"][f"{q}.{mode}"]
                hw = bytes.fromhex(marks["words"][str(lab["sites"][1])])
                h = lab["sites"][1]
                Y = [
                    value
                    for op, value in zip(
                        (v for v in hw if v >= 3), marks["marks"][1], strict=True
                    )
                    if op == 3 + chart[h][1].index(p)
                ]
                bits = tuple(int(Y[t - 1] == Y[t - 2]) for t in PROBES)
                assert bits[0] == bits[2]
                paired[mode, bits[0], bits[1]] += 1
            assert lab["runs"][f"{q}.on"]["loss"] == lab["runs"][f"{q}.idle"]["loss"]
        for mode in ("idle", "on"):
            joint = tuple(paired[mode, u, v] for u, v in product(range(2), repeat=2))
            assert joint == (
                (6, 0, 0, 18)
                if mode == "idle"
                else ((0, 6, 2, 16) if p == 662994 else (0, 6, 10, 8))
            )
            print("C before and after", p, mode, joint)
        assert weights == {
            (b, k, d): 1 + 2 * b for b, k, d in product((0, 1), (1, 2, 3), dset)
        }

        def bc(b, k, d):
            return b, int((b * k + d) % 4 != 0)

        forward = (
            {("01", "10"): 2, ("01", "11"): 4}
            if p == 662994
            else {("00", "11"): 3, ("01", "10"): 1, ("01", "11"): 2}
        )
        assert edges == {**forward, **{(v, u): 3 * n for (u, v), n in forward.items()}}
        assert dose == {1: 8, 3: 8, 0: 6, 4: 2}
        for turn in (0, 1):
            out = Counter()
            for (b, k, d), n in weights.items():
                out[bc(b ^ turn, k, d)] += n
            counts = tuple(out[x] for x in product(range(2), repeat=2))
            assert (
                counts
                == (
                    {
                        662994: ((0, 6, 6, 12), (0, 18, 2, 4)),
                        1728332: ((3, 3, 3, 15), (9, 9, 1, 5)),
                    }[p][turn]
                )
            )
            print(p, turn, counts)
        print("Y dose counts", dose)
    assert total == 1878578
    print("non-sink payments", total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
