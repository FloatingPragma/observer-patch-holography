"""Price fixed jobs using the received and issued payments in the shell books."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "headline.py"))
T = run_path(
    str(HERE.parents[2] / "experiments/tidal_shape/registration/sky/triple.py")
)
SHA = "524cd66d2fde74619ebc322d0f2f0a3bbd6e9504af5a5c301a29a76c96b2619a"


def job(issues):
    """Net needs and disjoint cycles of final destinations."""
    receipts = Counter(v for out in issues.values() for v in out)
    need = {u: len(out) - receipts[u] for u, out in issues.items()}
    last = {u: out[-1] for u, out in issues.items() if out}
    cycles = set()
    for u in last:
        seen = []
        while u in last and u not in seen:
            seen.append(u)
            u = last[u]
        if u in seen:
            cycles.add(frozenset(seen[seen.index(u) :]))
    return need, cycles


def minimum(task, funds):
    need, cycles = task
    gap = {u: d - funds[u] for u, d in need.items()}
    return sum(max(0, d) for d in gap.values()) + sum(
        all(gap[u] >= 0 for u in c) for c in cycles
    )


def interval(task, left, right):
    """Return the constant, lower and upper endpoints for a fixed placement."""
    need, cycles = task
    a, b = need[left], 1040 - need[right]
    fixed = set(need) - {left, right}
    cost = sum(max(0, need[u]) for u in fixed)
    shared = False
    for c in cycles:
        if any(need[u] < 0 for u in c & fixed):
            continue
        if left in c and right in c:
            shared = True
        elif left in c:
            a += 1
        elif right in c:
            b -= 1
        else:
            cost += 1
    if shared and a >= b:
        return cost + a - b + 1, b - 1, a + 1
    return cost + max(0, a - b), min(a, b), max(a, b)


def restricted(w, issues, funds):
    # Keep donor issues only. The native service also has relay replies.
    for u, m, paid_by in ((3, 705, {10: 234, 8: 107}), (10, 859, {3: 276, 23: 132})):
        end = [i for i, v in enumerate(w[u], 1) if v < 0][m - 1]
        assert Counter(v for v in w[u][:end] if v > 0) == paid_by
    for p, charge in ((705, 3), (704, 2)):
        task = job({3: issues[3][:p], 10: issues[10][:859]})
        assert task[0] == {3: p - 287, 10: 859 - p // 3}
        assert task[1] == ({frozenset((3, 10))} if p == 705 else set())
        assert minimum(task, funds) == charge
        k, lo, hi = interval(task, 3, 10)
        if p == 705:
            assert (k, lo, hi) == (3, 415, 419)
        for x in range(1041):
            f = Counter({3: x, 10: 1040 - x})
            assert minimum(task, f) == k + max(0, lo - x, x - hi)


def check():
    data = H["R"]["read"](HERE / "records.json.gz", SHA)
    assert [r[0] for r in data] == [
        [rev, 0, 0, cmd, 113, 118] for rev, cmd in product((False, True), (0, 1))
    ]
    for key, *rows in data:
        tasks = {}
        for params, _, raw in rows:
            if params[-1] != -1:
                continue
            amounts, _ = H["observe"](key[0], raw)
            assert amounts == params[:4]
            x, y, h, k = map(int, amounts)
            f = Counter({3: x - h, 21: h, 10: y - k, 38: k})
            w = T["decode"](key, raw)
            issues = {u: [-v for v in word if v < 0] for u, word in w.items()}
            assert len(issues) == 8 and all(issues.values())
            for u in w:
                paid_by = Counter(v for v in w[u] if v > 0)
                assert all(paid_by[v] == issues[v].count(u) for v in w)
            task = job(issues)
            assert not task[1] and all(task[0][u] == f[u] for u in w)
            tasks[x, 21 if h else 3, 38 if k else 10] = (f, task)
            if key[3] == 0 and (x, h, k) == (416, 0, 0):
                restricted(w, issues, f)
        assert len(tasks) == 24
        for target, task in tasks.values():
            for (x, left, right), (f, _) in tasks.items():
                bill = minimum(task, f)
                assert 2 * bill == sum(abs(f[u] - target[u]) for u in H["DONORS"])
                base, lo, hi = interval(task, left, right)
                assert bill == base + max(0, lo - x, x - hi)
        reference = tasks[416, 3, 10][1]
        prices = [minimum(reference, tasks[x, 3, 10][0]) for x in H["PLAN"]["left"]]
        assert prices == [312, 104, 0, 208, 312, 520]
        print("priority, command, fixed 416 job", key[0], key[3], prices)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
