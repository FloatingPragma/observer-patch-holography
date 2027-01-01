"""Can A detect the bad words before Y or X reveals any outcome?"""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "check.py"))
X, A, Y = C["X"], C["A"], C["Y"]


def local(tape, issued, arrived):
    # A enters with one resident. At most two units arrive before
    # service. Each run of receipts is therefore one local intake.
    issues = 0
    marks = []
    alone = []
    for i, t in enumerate(tape):
        if t == issued:
            issues += 1
        elif t == arrived:
            marks.append(3 * issues)
            n = len(marks)
            if 53 <= n <= 265:
                assert len(alone) == n - 1
                w = marks[-53:]
                yield (
                    n,
                    bytes(b - a for a, b in zip(w, w[1:])),
                    alone[-1],
                    any(alone[-2:]),
                )
            if n == 265:
                return
            alone.append((i == 0 or tape[i - 1] < 3) and tape[i + 1] < 3)
    raise ValueError("incomplete")


def all_starts(tree, lookup):
    # After a return to A the last door at X is fixed. The other
    # ten downstream hands are unconstrained, including mutual pairs.
    def step(state):
        hand = list(state)
        answers = bytearray()
        for trip in range(1, 4):
            prev, u = A, X
            while u not in (-1, A):
                hand[u] = (hand[u] + 1) % 3
                if u == Y:
                    answers.append(3 * prev + hand[u])
                prev, u = u, tree[u][hand[u]]
            if u == A:
                return tuple(hand), 3 * trip, bytes(answers)
        raise AssertionError("Three X issues must include A")

    states = [(tree[X].index(A), -1) + z for z in product(range(3), repeat=10)]
    transitions = {s: step(s) for s in states}
    shorter = {}
    ambiguous = False
    for s in states:
        key = bytearray()
        for _ in range(52):
            s, n, _ = transitions[s]
            key.append(n)
        target = bytearray()
        while len(target) < 216:
            s, _, pairs = transitions[s]
            target.extend(pairs)
        assert lookup[bytes(key)][1] == target[:216]
        ambiguous |= shorter.setdefault(bytes(key[1:]), target[:216]) != target[:216]
    assert ambiguous and len(states) == 59049
    print("starts", len(states), "short collision", ambiguous, flush=True)


def score(row, lookup):
    d, slots = C["R"]["contacts"](row, A)
    a = bytes.fromhex(row["words"][A])
    assert len(slots[A]) == 2 and row["stock"][A] == 1
    forecasts = list(local(a, d[A].index(X), slots[A][X]))
    k = row["first"][X]
    cycle = d[X][k:] + d[X][:k]
    offset = int(cycle.index(Y) < cycle.index(A))
    y = bytes.fromhex(row["words"][Y])
    crossings = [i for i, t in enumerate(y) if t == slots[Y][X]]
    results = Counter()
    for n, key, one, two in forecasts:
        j = n - 1 + offset
        at = crossings[j]
        assert at + 432 <= len(y)
        if key not in lookup:
            status = "absent"
        else:
            predicted = bytes(
                v for p in lookup[key][1] for v in (slots[Y][p // 3], p % 3)
            )
            status = "right" if y[at : at + 432] == predicted else "wrong"
        results[one, two, status] += 1
    return results


def release(base, extras):
    native = run_path(str(HERE.parent / "acquire.py"))
    a, ids = native["setup"](
        base["level"], base["priority"], "long", base["sites"][12:]
    )
    assert ids == base["sites"]
    a.stock[ids] = base["stock"]
    for i, amount in extras.items():
        a.stock[ids[i]] += amount
    data = native["measure"](a, ids, "long", False)
    assert data == native["measure"](a, ids, "long", True)
    return dict(base, **data, stock=a.stock[ids].tolist(), first=a.hand[ids].tolist())


def pair(row, lookup):
    other = row | C["P"]["M"]["rows"]("pair.json.gz")
    d, slots = C["R"]["contacts"](row, A)
    keys = []
    a, b = [bytes.fromhex(r["words"][X]) for r in (row, other)]
    assert a[:312] == b[:312] and a[312] != b[312]
    for r, credit, who in ((row, 70, 8), (other, 72, 6)):
        tape = bytes.fromhex(r["words"][A])
        n, key, *_ = next(local(tape, d[A].index(X), slots[A][X]))
        keys.append(key)
        assert n == 53
        y = bytes.fromhex(r["words"][Y])
        assert [i for i, v in enumerate(y) if v == slots[Y][X]][52] == 2 * (credit - 1)
        assert d[Y][lookup[key][1][0] % 3] == who
        assert all(k[2] == "right" for k in score(r, lookup))
    assert keys[0][:-1] == keys[1][:-1] and (keys[0][-1], keys[1][-1]) == (6, 3)
    print("distinct", [(j + 1, a, b) for j, (a, b) in enumerate(zip(*keys)) if a != b])


def main(fresh):
    rows = C["P"]["M"]["rows"]
    records = rows("busy.json.gz")
    F = run_path(str(HERE.parent / "future.py"))
    total = defaultdict(Counter)
    for level in (2, 202):
        base = next(r for r in rows("moved.json.gz") if r["level"] == level)
        d, _ = C["R"]["contacts"](base, A)
        tree = [[v if v < 12 else -1 for v in a] for a in d[:12]]
        lookup, _, _ = C["build"](tree)
        all_starts(tree, lookup)
        for r in records:
            if r["level"] != level:
                continue
            depth = r["depth"]
            total["original", depth] += score(r, lookup)
            if depth > 2:
                continue
            for case in rows("balance.json.gz"):
                if not all(
                    r[field] == case[field] for field in ("level", "priority", "depth")
                ):
                    continue
                trial = r | case
                chart = C["R"]["contacts"](trial, A)
                tapes = [bytes.fromhex(w) for w in trial["words"]]
                ok = F["separated"](tapes, *chart, require_root=False)
                total["balance", depth, ok] += score(trial, lookup)
                if (level, depth, r["priority"], case["seed"]) == (2, 2, False, 1492):
                    pair(trial, lookup)
            if not fresh:
                continue
            for j in range(1, 14):
                trial = release(r, {7: j})
                tapes = [bytes.fromhex(w) for w in trial["words"]]
                ok = F["separated"](
                    tapes, *C["R"]["contacts"](trial, A), require_root=False
                )
                total["seven", level, depth, ok] += score(trial, lookup)
            if depth == 2:
                for val in range(1200, 3201, 400):
                    total["change", level] += score(release(r, {12: val}), lookup)

    def check(groups, expected):
        hits = Counter()
        for group in groups:
            for (one, two, outcome), n in total[group].items():
                hits[outcome if two else "reject"] += n
        observed = tuple(hits[k] for k in ("right", "wrong", "absent", "reject"))
        print(groups, observed, flush=True)
        assert observed == expected

    check([("original", i) for i in range(1, 5)], (2556, 0, 0, 852))
    assert sum(total["original", i][False, True, "right"] for i in (2, 3, 4)) == 142
    assert total["original", 1][False, False, "wrong"] == 100
    check([("balance", 1, False)], (0, 0, 0, 13632))
    check([("balance", 2, True)], (12764, 0, 0, 16))
    check([("balance", 2, False)], (584, 154, 114, 0))
    if fresh:
        check([("seven", i, 1, False) for i in (2, 202)], (0, 0, 0, 11076))
        check([("seven", i, 2, False) for i in (2, 202)], (10468, 298, 296, 14))
        check([("change", i) for i in (2, 202)], (432, 0, 516, 4164))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main("--native" in sys.argv)
