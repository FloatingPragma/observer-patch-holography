"""A report at 131 before a remote receipt at 170, on matched copies."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RADAR = HERE.parents[3] / "radar"
F = run_path(str(HERE / "further.py"))
D = F["D"]
A = run_path(str(HERE / "arrival.py"))
DIGEST = "34050e9dc634dd1ac125abf4f9afcc6cecb031cf831afe368c3d4d32ba4ba317"

THIRD = "9abacf242ac5dcc90e58fa9b8953ee617b43934a08cdb322713d3bf6caa84056"


def menu(buyers, extra):
    if extra:
        return {(u, 31, v) for u in (14, 31) for v in buyers}
    return {(u,) for u in buyers} | set(combinations_with_replacement(buyers, 2))


def acquire(extra=False):
    lab = run_path(str(RADAR / "dispatch_acquire.py"))
    buyers = lab["BUYERS"]
    orders = menu(buyers, extra)
    plans = {
        "further7-" + "-".join(map(str, order)): (
            (46, 14, 1),
            *((None, t, 7) for t in buyers),
            *((None, u, 1) for u in order),
            (None, 135, 2),
        )
        for order in sorted(orders)
    }
    for row in lab["SET"]["NATIVE"]["SOURCE"].values():
        assert row["collar"]["grants"].setdefault("135", 0) == 0
    rows = {}
    lab["take"](
        rows,
        "B",
        lab["SET"]["SOURCE"]["B"],
        plans,
        None,
        ((50, 131), (14, 131), (170, 135), (12, 131), (46, 131)),
    )
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


def read(extra=False):
    raw = decompress(
        (HERE / ("third.json.gz" if extra else "remote.json.gz")).read_bytes()
    )
    assert sha256(raw).hexdigest() == (THIRD if extra else DIGEST)
    rows = json.loads(raw)
    buyers = D["BUYERS"]
    expected = menu(buyers, extra)
    earlier = D["archive"]("further", F["FURTHER"])
    N = D["N"]
    source = json.loads(decompress((N["R"]["LOOPS"] / "source.json.gz").read_bytes()))
    for key, entry in rows.items():
        order = tuple(map(int, key.split("-")[1:]))
        expected.remove(order)
        panel = entry["panel"]
        reports = entry["marks"]
        if len(order) == 1:
            assert earlier[key]["panel"] == panel
            assert earlier[key]["marks"]["135"] == reports["135"]
        _, r = N["F"]["disclosed"]("plain/" + key, dict(panel, words={}), source)
        ports = {int(u): v for u, v in r["roster"].items()}
        w = {
            int(u): N["S"]["answer"](int(u), bytes.fromhex(t), ports)
            for u, t in panel["words"].items()
        }
        assert [r["start"][str(u)][0] for u in (131, 170)] == [23, 16]
        i = [i for i, (inc, _) in enumerate(w[131]) if inc][105 - 24]
        j = [i for i, (inc, _) in enumerate(w[170]) if inc][101 - 17]
        # Direct causal witness with no scheduler time
        sent = sum(e == (0, 170) for e in w[131][: i + 1])
        seen = sum(e == (1, 131) for e in w[170][: j + 1])
        assert seen > sent
        x, y = [reports[str(u)]["131"][105 - 24] for u in (50, 14)]
        target = reports["135"]["170"][101 - 17]
        yield order, x, y, target, w, r, key, reports, (sent, seen)
    assert not expected


def transfer():
    first, second, complete, expanded = {}, {}, {}, {}

    def sig(w, m, h, us, hs, seen):
        last = [j for j, (inc, _) in enumerate(w[131]) if inc][h - 24]
        seq = w[131][: last + 1]
        assert seq.count((0, 170)) < seen
        return seq, tuple(m[str(u)]["131"][i - 24] for u in us for i in hs)

    opposing = {}
    trained_groups = [Counter(), Counter(), Counter()]

    def rows(extra):
        for k, _, _, target, w, r, key, reports, (_, seen) in read(extra):
            a = sig(w, reports, 110, (12, 14), (106, 108, 110), seen)
            b = sig(w, reports, 112, (46,), (107, 112), seen)
            c = sig(w, reports, 110, (12, 14), range(24, 111), seen)
            gain = reports["50"]["131"][108 - 24]
            assert expanded.setdefault((a, gain), target) == target
            if extra and k[-1] == 44:
                _, history = A["prior"](w, r, key, 29)
                assert gain == history[107][50]
                opposing[k[0]] = history
            yield k, a, b, c, target

    for k, a, b, c, t in rows(False):
        for i, value in enumerate((a, b, c)):
            if i != 1 or len(k) == 2:
                trained_groups[i][value] += 1
        assert first.setdefault(a, t) == t
        if len(k) == 2:
            assert second.setdefault(b, t) == t
        complete.setdefault(c, []).append(k)
    assert (len(first), len(second), len(complete)) == (86, 48, 89)
    assert [sorted(v) for v in complete.values() if len(v) > 1] == [
        [(14, 31), (31, 31)]
    ]
    extra = {k: (a, b, c, t) for k, a, b, c, t in rows(True)}
    assert extra[14, 31, 31] == extra[31, 31, 14]
    table = Counter()
    for u in D["BUYERS"]:
        a, _, c, t = extra[14, 31, u]
        d, _, f, z = extra[31, 31, u]
        table[a == d, t == z, c == f] += 1
    assert table == {
        (False, True, False): 5,
        (False, False, False): 4,
        (True, True, False): 2,
        (True, False, True): 1,
    }
    unique = {tuple(sorted(k)): v for k, v in extra.items()}
    assert len(unique) == 23
    for idx, trained, want in [(0, first, (15, 8, 0)), (1, second, (10, 9, 4))]:
        count = Counter(
            "new"
            if v[idx] not in trained
            else "correct"
            if trained[v[idx]] == v[3]
            else "miss"
            for v in unique.values()
        )
        assert (count["new"], count["correct"], count["miss"]) == want
    for i, expected in enumerate(((18, 5, 1, 11), (9, 32, 14, 53), (22, 1, 1, 7))):
        fresh = Counter(v[i] for v in unique.values())
        equal = Counter((v[i], v[3]) for v in unique.values())

        def pairs(counts):
            return sum(n * (n - 1) // 2 for n in counts.values())

        shared = sum(n * trained_groups[i][value] for value, n in fresh.items())
        assert (
            len(fresh),
            pairs(fresh),
            pairs(fresh) - pairs(equal),
            shared,
        ) == expected
    a, _, c, t = extra[14, 31, 44]
    d, _, f, z = extra[31, 31, 44]
    assert a == d and a not in first and c == f and (t, z) == (118, 120)
    p, q = opposing[14], opposing[31]
    assert [p[107][50], q[107][50]] == [212, 213]
    for i in range(23, 110):
        differing = {
            u
            for u in p[i].keys() | q[i].keys()
            if u % 2 == 0 and p[i].get(u, 0) != q[i].get(u, 0)
        }
        assert differing == (
            set() if i < 107 else {50} if i < 109 else {48, 50, 54, 102}
        )
    assert len(expanded) == 100
    print(
        "23 new purchases. Eight familiar inputs pass, 15 new. Three fixed partners required by 110 on all 113."
    )


def check():
    words, marks, targets = {}, {}, {}
    direct = {}
    misses = Counter()
    for order, x, y, target, w, r, key, reports, (sent, seen) in read():
        assert sent == 27 and seen == (32 if order == (50, 50) else 33)
        misses[len(order), 50] += target != (117 if x == 205 else 118)
        misses[len(order), 14] += target != (117 if y in (325, 326) else 118)
        _, history = A["prior"](w, r, key, 29)
        stops = [i for i, (flag, _) in enumerate(w[131]) if flag]
        assert len(history) >= 119
        for u in (12, 14, 46, 50):
            assert list(reports[str(u)]["131"][:96]) == [
                m.get(u, 0) for m in history[23:119]
            ]
        marks[order] = history
        targets[order] = target
        words[order] = {
            i: w[131][: stops[i - 24] + 1]
            for i in (104, 105, 109, 110, 111, 112, 113, 118, 119)
        }
        direct[order] = seen
    assert misses == {(1, 50): 0, (1, 14): 0, (2, 50): 58, (2, 14): 60}
    all_keys = set(targets)
    singles = {k for k in all_keys if len(k) == 1}
    doubles = all_keys - singles
    assert Counter(targets[k] for k in singles) == {117: 9, 118: 3}
    assert Counter(targets[k] for k in doubles) == {117: 2, 118: 62, 120: 14}

    def mark(k, u, i):
        return marks[k][i - 1].get(u, 0)

    def diffs(a, b, h):
        assert targets[a] != targets[b] and words[a][h] == words[b][h]
        return {
            u
            for p, q in zip(marks[a][23:h], marks[b][23:h], strict=True)
            for u in p.keys() | q.keys()
            if u % 2 == 0 and p.get(u, 0) != q.get(u, 0)
        }

    def decide(keys, h, tests):
        # The lookup key is only the local signed prefix and specified reports.
        table = {}
        for k in keys:
            sig = words[k][h], tuple(mark(k, u, i) for u, i in tests)
            table.setdefault(sig, set()).add(targets[k])
        pending = set()
        for k in keys:
            sig = words[k][h], tuple(mark(k, u, i) for u, i in tests)
            if len(table[sig]) > 1:
                pending.add(k)
            else:
                # A later dispatch from 131 reaches 170 by its 101st receipt.
                assert words[k][h].count((0, 170)) < direct[k]
        return pending

    assert not diffs((12,), (31,), 104)
    assert not decide(singles, 105, [(50, 105)])
    assert not diffs((12,), (12, 12), 109)
    assert [targets[k] for k in ((12,), (12, 12))] == [117, 118]
    assert [mark(k, 12, 110) for k in ((12,), (12, 12))] == [336, 338]
    assert diffs((12,), (12, 14), 110) == {12}
    assert diffs((5,), (5, 14), 110) == {14, 46}
    assert diffs((14, 46), (46,), 110) == {14, 50}
    assert not decide(
        all_keys, 110, [(u, i) for u in (12, 14) for i in (106, 108, 110)]
    )
    assert not decide(doubles, 112, [(46, 107), (46, 112)])

    pair_tests = [((12, 46), (27, 46)), ((29, 50), (5, 50)), ((31, 46), (46, 46))]
    for h, expected in [(111, set()), (112, {46})]:
        assert set.intersection(*(diffs(a, b, h) for a, b in pair_tests)) == expected
    blockers = [
        ((14, 71), (71,)),
        ((5,), (5, 14)),
        ((12, 46), (27, 46)),
        ((12, 12), (27,)),
        ((14, 25), (25,)),
        ((46,), (5, 46)),
        ((12,), (12, 12)),
        ((0,), (0, 31)),
    ]
    assert not set.intersection(*(diffs(a, b, 118) for a, b in blockers))
    tests = []
    pending = all_keys
    counts = []
    for h in (109, 113, 119):
        tests.append((14, h))
        left = decide(pending, h, tests)
        if h == 109:
            assert (50, 50) not in left
        counts.append(len(pending) - len(left))
        pending = left
    assert counts == [47, 33, 10]
    assert not pending
    assert [mark(k, 14, 119) for k in ((12, 12), (27,))] == [350, 349]
    assert [targets[k] for k in ((12, 12), (27,))] == [118, 117]
    print(
        "170[101] forecast at 131. Twelve singles pass, pairs miss 58 and 60. All 90 with 12 and 14 by 110. With 14 at 109,113,119:",
        counts,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Add --acquire for both traversals.")
    if sys.argv[1:]:
        assert sha256(acquire()).hexdigest() == DIGEST
        assert sha256(acquire(True)).hexdigest() == THIRD
    check()
    transfer()
