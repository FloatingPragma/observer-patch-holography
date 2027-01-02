"""Compare paid clock returns. Never give U's undisclosed receipts to the predictor."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MEM = run_path(str(HERE.parent / "portable/timing/memory/read.py"))
R = MEM["R"]
A, P, Q = (R[k] for k in ("A", "P", "Q"))
U, C = R["U"], R["C"]
DATA = {
    "second.json.gz": "e558a59e0975db2796c6967faeb39553ed676330d3a6a8834ff92adb7c301fec",
    "receipts.json.gz": "5e3904c429c1e8bcc472ef9484cee0928c2559af4def22265bcbbd0f126c4c8d",
}


def retrieve(file):
    raw = decompress((HERE / file).read_bytes())
    assert sha256(raw).hexdigest() == DATA[file]
    return json.loads(raw)


MAIN = "second.json.gz"
FIRST = "receipts.json.gz"
CORE = {U, 65157, 65171}
V = R["V"]
SINGLE = ("h", V, (65161,))
SELECTED = (54, 71, 84)
FLAGS = ((0, 0), (1, 0), (0, 1), (1, 1))


def views(filename, rev):
    paired = {}
    for r, flip, i, nodes, arms in retrieve(filename):
        if r != rev:
            continue
        assert len(set(nodes)) == len(nodes) == 166
        assert tuple(tuple(a[0]) for a in arms) == FLAGS
        for flags, before, _, page, *_ in arms:
            # Ordinals refer to free service only. Both endpoints restart together.
            assert all(not s for u, s in zip(nodes, before, strict=True) if u in CORE)
            key = i, tuple(flags), flip
            assert key not in paired
            paired[key] = {
                u: bytes.fromhex(s) for u, s in zip(nodes, page, strict=True)
            }
    assert len(paired) == 48
    for i in (*SELECTED, 1, 12, 3):
        for flags in FLAGS:
            yield i, flags, paired[i, flags, False], paired[i, flags, True]


def clocks(cal, bundle, trial):
    _, chart, at, _ = bundle
    s, g, n, _ = A["ledger"](chart, trial, CORE, 24)
    e = A["matched"](s, g)
    R["witness"](e)
    paths = Q["returns"](at, e, n)[:21]
    assert len(paths) == 21 and all(R["compare"](cal, cal[2], z) for z in paths)
    assert MEM["assess"](bundle, trial, core=True) == [False] + [True] * 20


def signed(graph, start, end):
    """Signed duration of a relay wait on the same search as the earlier reader."""
    todo = [(start, (), ())]
    seen = {start}
    for vertex, plus, minus in todo:
        if vertex == end:
            return plus, minus
        for dest, a, b in graph[vertex]:
            if dest not in seen:
                seen.add(dest)
                todo.append((dest, plus + a, minus + b))
    raise AssertionError("No signed path through disclosed entries")


def follow(cal, led, graph, path):
    sent, got, n, issue = led
    j = 11
    skipped = 0
    terms = plus = minus = ()
    fails = []
    for x, y in pairwise(path):
        available = [k for k in range(j, 43) if (x, k, y) in issue]
        assert available, "No issue to the next receiver in 42 intakes"
        k = available[0]
        if x == U:
            start = k
            assert 11 <= start <= 13
        elif k > j:
            a, b = signed(graph, (x, j), (x, k))
            plus += a
            minus += b
            skipped += k - j
            if not R["compare"](cal, a, b + cal[2] * (k - j)):
                fails.append((x, j, k))
                assert x == V and k == j + 1
                assert SINGLE in b and SINGLE not in a
        terms += (("f", x, y), ("h", x, n[x, k]))
        key = issue[x, k, y]
        if y != U:
            j, mark = got[key]
            assert mark == sent[key][1]
    assert key[:2] == (C, U) and key not in got
    hops = (len(path) - 1) // 2
    travel = R["compare"](cal, terms, cal[2] * hops)
    # The earlier separate tests fail together, exactly once per blank.
    assert travel == (not fails)
    if fails:
        assert (
            terms.count(SINGLE) == 1 and minus.count(SINGLE) == 1 and SINGLE not in plus
        )
    # Retrospective change: test the sum against the very same calibration.
    assert R["compare"](cal, terms + plus, minus + cal[2] * (hops + skipped))
    return key, sent[key], start + hops + skipped, fails


def predict(cal, chart, panel, prefix, others):
    assert U not in others
    led = A["ledger"](chart, others, panel - {U}, 42)
    for dst, src in zip(led, A["ledger"](chart, {U: prefix}, {U}), strict=True):
        assert dst.keys().isdisjoint(src)
        dst.update(src)
    graph = R["links"](cal, *led[:3])
    return [follow(cal, led, graph, path) for path in R["ROUTES"]]


def perturb(s, g, n):
    """Increase only the handling at V when its sole payer is outside the panel."""
    e = A["matched"](s, g)
    R["witness"](e)
    adj = defaultdict(list)
    for (x, y, _), (i, j) in e.items():
        h = int(("h", x, n[x, i]) == SINGLE)
        adj[x, i].append(((y, j), 0, h, 1))
        adj[y, j].append(((x, i), 0, h, -1))
    assert Q["ordered"](({"normal": 0, SINGLE: 1}, {}, adj, []), {SINGLE: 1}) == []


def audit(rev):
    bundle = MEM["build"](rev)
    _, chart, at, panel = bundle
    trials = MEM["setup"](rev)[-1]
    cal = R["train"](chart, at, panel, trials)
    assert 65161 not in panel and SINGLE in cal[0]
    # An isolated change of this handling time preserves the calibration.
    assert all(cal[0][SINGLE] not in row for row in cal[1].values())
    for i in R["TRAIN"]:
        s, g, n, _ = A["ledger"](chart, trials[i], panel, 80)
        perturb(s, g, n)
    for name in (FIRST, MAIN):
        fails = Counter()
        distinct = Counter()
        for i, flags, trial, other in views(name, rev):
            if name == MAIN:
                prefix = MEM["through"](trial[U], 11, chart, C)
                pred = predict(
                    cal, chart, panel, prefix, {w: trial[w] for w in panel - {U}}
                )
            # Reveal both complete books only after the prediction is fixed.
            clocks(cal, bundle, trial)
            changed = {u for u in trial if P["reverse_intakes"](trial[u]) != other[u]}
            assert changed == (
                {65163} if name == FIRST and i == 71 and flags == (0, 0) else set()
            )
            if name == FIRST:
                if changed:
                    assert trial[65163][:3] == bytes((4, 5, 2))
                    assert other[65163][:3] == bytes((4, 3, 2))
                continue
            s, g, n, _ = A["ledger"](chart, trial, panel, 42)
            perturb(s, g, n)
            for k, (key, ticket, date, miss) in enumerate(pred):
                assert s[key] == ticket and g[key] == (date, ticket[1]) and date <= 22
                assert g[C, U, key[2] + 1][0] > date
                assert bool(miss) == (flags == (0, 0) and k == 2)
                if miss:
                    v = 13 if i in (*SELECTED, 3) else 12
                    assert miss == [(V, v, v + 1)]
                    assert pred[0][0] == key == pred[3][0] and date == 17
                    fails[i] += 1
            assert len({x[0] for x in pred}) == 2
            distinct[i] += 2
            single = (
                (15, 15, 15, 16)
                if i in SELECTED
                else (15, 15, 15, 17)
                if i == 3
                else (17, 17, 17, 18)
            )
            assert (
                tuple(x[2] for x in pred)
                == ((17, 15, 17, 17), single, (16, 16, 16, 18))[sum(flags)]
            )
        if name == MAIN:
            assert fails == {i: 1 for i in (*SELECTED, 1, 12, 3)}
            assert sum(distinct.values()) == 48
            print(
                "Separate tests 45/48 selected and 45/48 controls. Joint 96/96, 48 distinct tickets."
            )
        print(name, rev, "24 releases, clock gaps 21 / 20, reversed priority checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for rev in (0, 1):
        audit(rev)
