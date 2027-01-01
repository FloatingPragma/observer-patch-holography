"""Changing two payments at fixed shares, with a remote test."""

from collections import Counter
from dataclasses import replace
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "fresh.py"))
P, U = F["P"], F["U"]
GATES = (30, 66)


def changed(opts):
    return next(i for i, (x, y) in enumerate(zip(opts[0][0], opts[1][0])) if x != y)


def arm_of(opts):
    return (10, 3) if changed(opts) in (5, 6) else (21, 38)


def setting(opts):
    W, V = arm_of(opts)
    i = changed(opts)
    u = U[i]
    v = V if u == W else W
    b = opts[0][1]
    if not (b[i - 1] and b[U.index(v) - 1]):
        return None
    which = next(n for n, (h, _) in enumerate(opts) if P["NEAR"][i][h[i]] == v)
    bits = list(b)
    bits[U.index(v) - 1] = 0
    return opts[which][0], bits, [v if k == which else u for k in range(2)]


def prepare(A, app, idx, opts, k, physical, rev):
    if physical:
        hand, bits, ways = setting(opts)
        src = ways[k]
    else:
        hand, bits = opts[k]
        src = None
    stock, h = app.stock.copy(), app.hand.copy()
    ids = [int(idx[v]) for v in U]
    stock[ids] = (1, *bits, 1)
    h[ids] = hand
    N = A["N"]
    b = N["Settlement"](replace(app, stock=stock, hand=h))
    b.advance(reverse=rev)
    assert b.settled and not b.debit.any() and not b.credit.any()
    if src:
        b = N["reserve"](b, [idx[src]])
        A["FUND"](b, [idx[src]], reverse=rev)
        assert b.settled and not b.remaining
    assert list(b.hand[ids]) == opts[k][0] and list(b.stock[ids][1:-1]) == opts[k][1]
    return b


def gaps(w, u, w_side):
    start, stop = (
        ((23 if u == 10 else 8), (3 if u == 10 else 38))
        if w_side
        else ((10 if u == 3 else 21), 42)
    )
    a, b = map(P["NEAR"][U.index(u)].index, (start, stop))
    mark = None
    out = []
    count = 0
    for i, c in enumerate(w):
        if c >= 3:
            count += 1
        if c == a:
            mark = count
        if c == b and mark is not None:
            out.append((i + 1, count - mark))
            mark = None
    return out


def amount(w, u, w_side, op, last_grant=0):
    # Remember a reading well before either grant can arrive.
    n = 18 if sum(x >= 3 for x in w) < 50 or (not w_side and op == "X") else 54
    k = [j + 1 for j, c in enumerate(w) if c >= 3][n - 1]
    last = gaps(w[:k], u, w_side)[-1][1]
    if op == "H":
        return 2
    if op == "X" and last_grant in (1, 3) and not w_side:
        return 4 - last_grant
    if op in ("X", "L"):
        return 3 if last == (3 if w_side else 2) else 1
    if op == "C":
        return 3 if w_side else 1
    raise ValueError(op)


def run(A, idx, b, first, arm, program, rev, restore=False, stop=None):
    W, V = arm
    x, y = int(idx[first]), int(idx[59 - first])
    a, c = int(idx[W]), int(idx[V])
    far = 8 if W == 10 else 23
    near = 31 - far
    z, t = int(idx[far]), int(idx[near])
    count = 900 if restore else 600
    duration = 240 if restore else 160
    queue = ([] if restore == "omit" else [(far, z, 195)]) + (
        [(near, t, 237), (far, z, 291)] if restore else []
    )
    bills = {}
    if stop:
        assert restore is True
        queue[-1] = (far, z, 315)
    r = A["N"]["reserve"](b, {x: count, y: count, a: 6, c: 6, z: 2, t: 1})
    offset = (first - int(r.progress[0])) % 2
    fund = A["FUND"]
    fund(r, {x: count}, limit=1 + offset, reverse=rev)
    assert r.debit[x] == 3 and r.debit[y] == 0
    pay = {y: count}
    log = []
    rounds = {a: 0, c: 0}
    for step in range(2, 2 * duration):
        fund(r, pay, limit=1, reverse=rev)
        pay = {}
        for u, i in ((W, a), (V, c)):
            j = rounds[i]
            if j < 2 and r.credit[i] >= GATES[j]:
                w = r.words(i).tobytes()
                pay[i] = amount(
                    w, u, u == W, program[j], next((k for v, p, k in log if v == u), 0)
                )
                log.append([u, len(w), pay[i]])
                rounds[i] += 1
        if stop:
            for u in (40, 19):
                cut = int(r.credit[idx[u]])
                if cut in (70, 110) and (u, cut) not in bills:
                    bills[u, cut] = stop(r, idx, u)
            if not queue:
                if len(bills) == 4:
                    break
                continue
        v, q, n = queue[0]
        if r.credit[q] >= n:
            assert rounds == {a: 2, c: 2}
            pay[q] = 1
            log.append([v, len(r.words(q)), 1])
            queue.pop(0)
            if not queue and not stop:
                break
    assert len(log) == (6 if restore == "omit" else 7 if restore else 5)
    fund(r, pay, limit=2 * duration - step, reverse=rev)
    assert r.debit[x] == r.debit[y] == 3 * duration
    for u, pos, size in log:
        assert r.funding_log[int(idx[u]), pos] == (size,)
    raw = [r.words(idx[v]).tobytes().hex() for v in U]
    marks = [
        r.front[i, : int(r.credit[idx[v]])].tolist() for i, v in enumerate((40, 19))
    ]
    if stop:
        assert len(bills) == 4
        return [log, raw, marks, [bills[u, n] for u in (40, 19) for n in (70, 110)]]
    return [log, raw, marks]


PROGRAMS = ("HH", "XX", "HX", "XH", "LL", "CH")


def acquire(pr, lead, restore=False, stop=None):
    A = run_path(str(HERE / "acquire.py"))["A"]
    app, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19)
    menu, _ = F["read"]("fresh")
    for i, (first, j, mode, opts) in enumerate(menu):
        if first != lead or mode != "door":
            continue
        arm = arm_of(opts)
        for k in (0, 1):
            physical = bool(setting(opts))
            if restore and not physical:
                continue
            start = [
                prepare(A, app, idx, opts, k, physical, rev) for rev in (False, True)
            ]
            for op in ("XX", "HX") if restore else PROGRAMS:
                if op in ("CH", "LL") and not physical:
                    continue
                a = run(A, idx, start[0], first, arm, op, False, restore, stop)
                assert a == run(A, idx, start[1], first, arm, op, True, restore, stop)
                yield [i, k, op, *a]


SHA = {
    "omit": "03d186e70459986504409f6a3ef5c585b42b3a5464bc3f5157b77d97cbd62b09",
    "switch": "7577eb108efbab28c2233648323f91a4e6d02f1514fc8f22faedbd3353bc6818",
    "restore": "c06f2b1f6d35178df025786407992b6f9a322b179f604da97b0f21218d223428",
}


def read(name):
    raw = decompress((HERE / f"{name}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA[name]
    return json.loads(raw)


def receipt(w, n):
    return [j + 1 for j, x in enumerate(w) if x >= 3][n - 1]


def sample(w, u, n, main=True, check_rates=False):
    prefix = w[: receipt(w, n)]
    xs = [x for pos, x in gaps(prefix, u, main)[-4:]]
    assert len(xs) == 4 and len(set(xs)) == 1
    if check_rates:
        # The two live directions each repeat after three receipts.
        doors = P["NEAR"][U.index(u)]
        for d, recipient in enumerate(doors):
            if recipient == 42:
                continue
            stamps = [
                sum(x >= 3 for x in prefix[:p]) for p, c in enumerate(prefix) if c == d
            ]
            assert (
                len(stamps) >= 5
                and [b - a for a, b in zip(stamps[-5:], stamps[-4:])] == [3] * 4
            )
    return xs[-1]


def turns(w):
    return tuple(
        (j - k) // 3 for k, j in enumerate(i for i, x in enumerate(w) if x >= 3)
    )


def steps(t, k):
    return tuple(b - a for a, b in zip(t[k - 1 : k + 3], t[k : k + 4]))


def check_row(row, opts, restore):
    i, k, op, log, raw, marks = row
    b = tuple(map(bytes.fromhex, raw))
    W, V = arm_of(opts)
    w, v = [b[U.index(u)] for u in (W, V)]
    delivery = setting(opts)
    for u, word in zip(U, b):
        issued = tuple(x for x in word if x < 3)
        assert all(y == (x + 1) % 3 for x, y in zip(issued, issued[1:]))
        assert issued[0] == (delivery[0] if delivery else opts[k][0])[U.index(u)]
    # Each rule uses only the buyer's own prior entries and its own earlier grant.
    chosen = {}
    for u in (W, V):
        book = b[U.index(u)]
        chosen[u] = []
        for n, rule, (_, cut, paid) in zip(
            GATES, op, [r for r in log if r[0] == u], strict=True
        ):
            j = receipt(book, n)
            while j < len(book) and book[j] >= 3:
                j += 1
            assert cut == j and paid == amount(
                book[:cut], u, u == W, rule, sum(chosen[u])
            )
            chosen[u].append(paid)
    far, near = (8, 23) if W == 10 else (23, 8)
    for (target, cut, size), (u, n) in zip(
        log[4:],
        (
            [(near, 237), (far, 291)]
            if restore == "omit"
            else [(far, 195), (near, 237), (far, 291)]
        )
        if restore
        else [(far, 195)],
        strict=True,
    ):
        book = b[U.index(u)]
        j = receipt(book, n)
        while j < len(book) and book[j] >= 3:
            j += 1
        assert (target, cut, size) == (u, j, 1)
    initial, mid, final = [sample(w, W, n, check_rates=True) for n in (18, 54, 90)]
    assert initial in (1, 3)
    assert sample(v, V, 18, False) == (2 if initial == 1 else 1)
    if delivery:
        assert initial == (1 if delivery[2][k] == W else 3)
    costs = [x + y for x, y in zip(chosen[W], chosen[V])]
    if op == "LL":
        assert (mid, final, costs) == (
            (1, 2, [4, 2]) if initial == 3 else (3, 1, [4, 4])
        )
        return None
    assert costs == [4, 4]
    if op == "CH":
        assert mid == final == (1 if initial == 3 else 2)
        return None
    assert sample(v, V, 54, False) == 1
    assert mid == (initial if op[0] == "H" else 4 - initial)
    assert final == (mid if op[1] == "H" else 4 - mid)
    assert sample(w, W, 115) == (final if restore == "omit" else 2)
    local, other = (40, 19) if W == 10 else (19, 40)
    t, z = [turns(b[U.index(u)]) for u in (local, other)]
    assert len(marks[0]) == len(turns(b[7])) and len(marks[1]) == len(turns(b[0]))
    periods = steps(t, 69)
    assert steps(z, 69) == (2,) * 4
    assert periods in (
        [(2,) * 4] if final == 3 or restore == "omit" else [(1, 3, 1, 3), (3, 1, 3, 1)]
    )
    if restore:
        assert sample(w, W, 138, check_rates=True) == (
            2 if restore == "omit" else final
        )
        assert steps(t, 101) == periods and steps(z, 101) == (2,) * 4
    return initial, mid, final, periods


def check():
    menu, _ = F["read"]("fresh")
    active = sum(bool(setting(opts)) for first, j, mode, opts in menu if mode == "door")
    assert active == 32
    words = {}
    for name, restore in (("switch", False), ("restore", True), ("omit", "omit")):
        counts = Counter()
        groups = read(name)
        for (pr, lead), group in zip(
            ((False, 40), (False, 19), (True, 40), (True, 19)), groups, strict=True
        ):
            expected = [
                (i, k, o)
                for i, (f, j, a, opts) in enumerate(menu)
                if f == lead and a == "door"
                for k in range(2)
                for o in (("XX", "HX") if restore else PROGRAMS)
                if setting(opts) or (not restore and o in ("HH", "HX", "XH", "XX"))
            ]
            assert [tuple(r[:3]) for r in group] == expected
            if "--native" in sys.argv:
                assert list(acquire(pr, lead, restore)) == group
            for row in group:
                i, k, op, log, raw, marks = row
                opts = menu[i][-1]
                if "--reports" in sys.argv:
                    assert (
                        F["R"]["C"]["reports"](pr, tuple(map(bytes.fromhex, raw)))
                        == marks
                    )
                result = check_row(row, opts, restore)
                if restore:
                    W, _ = arm_of(opts)
                    w = bytes.fromhex(raw[U.index(W)])
                    # The same two local questions, even if the first pulse was omitted.
                    words.setdefault((i, op, pr), set()).add(
                        (sample(w, W, 115), sample(w, W, 138))
                    )
                counts[op if result is None else result[2]] += 1
        print(name, counts, flush=True)
        assert counts == (
            {1: 128, 3: 128} if restore else {1: 1312, 3: 1312, "CH": 128, "LL": 128}
        )
    assert len(words) == 128 and all(
        w == {(1, 2), (3, 2), (2, 1), (2, 3)} for w in words.values()
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
