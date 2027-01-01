"""Read X and Y on their own books. No global ordering or service times in echo()."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CREW = (33358336, 32670721, 33363969, 33358343)
N, W, P, Z = CREW
X, Y = 32670723, 32670744
BUYERS = (32670726, 32676864, 33360896, 33363974, 33358338, 33358340)
DOORS = dict(
    zip((*CREW, *BUYERS, X, Y), (1, 2, 2, 2, 2, 0, 2, 2, 1, 1, 0, 2), strict=True)
)
ORDERS = ("NNNNPWWPPW", "NNPNWWNPPW")
CONTROLS = ("spend", "retire", "restore", "omitP", "omitZ", "both")


def trials():
    i = 0
    for order, control, flip in product(ORDERS, CONTROLS, range(2)):
        for pulse in range(16, 33) if control == "spend" else [18, 31]:
            yield str(i), order, control, flip, pulse
            i += 1


def jobs(buyer, deposits, control):
    if control == "retire":
        return 0
    if control == "both" and buyer in (BUYERS[3], BUYERS[5]):
        return 1
    if (control, buyer) in (("omitP", BUYERS[3]), ("omitZ", BUYERS[5])):
        return 0
    return (3 if control == "restore" else 1) * int(buyer in deposits)


def echo(row, flip):
    """Threshold X+8. The first direct receipt from Y starts X's free book."""
    xbook = bytes.fromhex(row["books"][str(X)])
    # Y is the middle slot at X in either priority.
    origin = xbook.index(4)
    assert origin in (0, 1) and all(c >= 3 for c in xbook[:origin])
    turn = next(j for j, m in enumerate(row["y"], 1) if m >= origin + 8)
    ybook = bytes.fromhex(row["books"][str(Y)])
    assert [c for c in ybook if c >= 3][turn - 1] == 3 + 2 * flip
    i, group, previous = 0, 0, False
    for op in xbook[origin:]:
        if op >= 3:
            i += 1
            if not previous:
                group += 1
                start = i
            if row["x"][origin + i - 1] >= turn:
                assert op == 4
                return turn, group, start, i
        previous = op >= 3
    raise ValueError("No return")


def predict(chart, order, control, pulse):
    """Predict both stamp books from doors, deposits and the mounted permissions."""
    stock = Counter(DOORS.keys())
    hand = Counter(DOORS)
    credits, known = Counter(), defaultdict(Counter)
    words, marks = defaultdict(bytearray), defaultdict(list)

    def send(u):
        k = hand[u]
        assert stock[u] > 1
        words[u].append(k)
        hand[u] = (k + 1) % 3
        stock[u] -= 1
        v = chart[u][0][k]
        if v < 0:
            stock[-1] += 1
        return v

    def receive(v, u):
        words[v].append(3 + chart[v][1].index(u))
        stock[v] += 1
        credits[v] += 1
        known[v] |= known[u]
        if v in (X, Y):
            known[v][v] = credits[v]
            marks[v].append(known[v][Y if v == X else X])

    def retire(v):
        assert stock[v] > 0
        stock[v] -= 1
        stock[-1] += 1

    funded = []
    for j, letter in enumerate(order):
        u = CREW["NWPZ".index(letter)]
        stock[u] += 1
        while u in CREW:
            v = send(u)
            assert v >= 0
            receive(v, u)
            u = v
        assert u in BUYERS
        if j < 4:
            funded.append(u)
        else:
            retire(u)
    flags = tuple(int(v in funded) for v in BUYERS)
    assert flags == ((0, 1, 1, 0, 1, 1) if order == ORDERS[0] else (0, 1, 1, 1, 1, 0))
    assert hand == Counter(DOORS) and (credits[N], credits[W]) == (5, 3)
    inquiry = tuple(bytes(words[u]) for u in (N, W))
    for u in BUYERS:
        n = jobs(u, funded, control)
        if n == 0:
            if u in funded:
                retire(u)
            continue
        stock[u] += n - int(u in funded)
        for j in range(n):
            v = send(u)
            if j == 0:
                assert v in CREW
            if v >= 0:
                receive(v, u)
                retire(v)
    assert (credits[N], credits[W]) == (5, 3 if control == "retire" else 4)
    assert stock[-1] == (
        18 if control == "restore" else 11 if control == "both" else 10
    )
    assert {u: n for u, n in stock.items() if u >= 0 and n} == dict.fromkeys(DOORS, 1)
    assert credits[Y] == 0 and credits[X] == int(control == "restore" and flags[-1])
    stock[Y] += pulse
    lane = idle = 0
    while idle < 2:
        pending = defaultdict(list)
        moved = False
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                moved = True
                v = send(u)
                if v >= 0:
                    assert v % 2 != lane
                    pending[v].append(u)
        for v, senders in pending.items():
            for u in sorted(senders, key=chart[v][1].index):
                receive(v, u)
        idle = 0 if moved else idle + 1
        lane = 1 - lane
    return inquiry, dict(
        books={str(k): v.hex() for k, v in words.items()},
        x=marks[X],
        y=marks[Y],
        out=stock[-1],
    )


def legs(r, flip):
    xwords = list(bytes.fromhex(r["books"][str(X)]))
    origin = xwords.index(4)
    xwords = xwords[origin:]
    ywords = list(bytes.fromhex(r["books"][str(Y)]))
    arrivals = [i for i, c in enumerate(xwords) if c == 4]
    direct = [i for i, c in enumerate(ywords) if c == 3 + 2 * flip]
    issues = [i for i, c in enumerate(xwords) if c == 0]
    assert len(issues) == len(direct)
    replies = [i for i, c in enumerate(ywords) if c == 2]
    assert len(replies) == len(arrivals)
    result = []
    for xi, yi in zip(issues, direct, strict=True):
        sent = sum(c >= 3 for c in xwords[:xi])
        turn = 1 + sum(c >= 3 for c in ywords[:yi])
        assert r["y"][turn - 1] == sent + origin
        old = ywords[:yi].count(2)
        if old == len(arrivals):
            break
        dest = arrivals[old]
        start = dest
        while start > 0 and xwords[start - 1] >= 3:
            start -= 1
        low = 1 + sum(c >= 3 for c in xwords[:start])
        credit = 1 + sum(c >= 3 for c in xwords[:dest])
        mark = sum(c >= 3 for c in ywords[: replies[old]])
        assert mark >= turn and r["x"][origin + credit - 1] == mark
        assert dest > xi
        result.append((sent, turn, low, credit, mark))
    return result


def buyer_order(chart, row):
    """F compares its eighth receipt from X with its fourth issue to X."""
    out, priority = chart[BUYERS[0]]
    book = bytes.fromhex(row["books"][str(BUYERS[0])])
    received = [j for j, k in enumerate(book) if k == 3 + priority.index(X)]
    sent = [j for j, k in enumerate(book) if k == out.index(X)]
    return received[7] < sent[3]


def check():
    raw = decompress((HERE / "echoes.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "dd18d150b2086c4500bb9d8d4f309ff7057a044486f19a4fdaaed5a9bc5e0fbf"
    )
    mounts = json.loads(raw)
    assert len(mounts) == 2 and mounts[0]["data"] == mounts[1]["data"]
    assert {
        k for k, v in mounts[0]["charts"][0].items() if v != mounts[1]["charts"][0][k]
    } == {"32670816", "32670820", "32670834"}
    before, counts = set(), Counter()
    for lab in mounts:
        charts = [{int(u): v for u, v in c.items()} for c in lab["charts"]]
        assert charts[0][X] == [[Y, BUYERS[0], BUYERS[-1]], [BUYERS[0], Y, BUYERS[-1]]]
        assert charts[0][Y][1][0] == X and charts[0][Y][0][2] == X
        assert charts[1] == {u: [out, inc[::-1]] for u, (out, inc) in charts[0].items()}
        assert set(lab["data"]) == {k for k, *_ in trials()}
        gaps = {}
        for name, order, control, flip, pulse in trials():
            signature, expected = predict(charts[flip], order, control, pulse)
            before.add((flip, signature))
            row = lab["data"][name]
            assert expected == row
            direct = legs(row, flip)
            counts["direct"] += len(direct)
            sends = bytes.fromhex(row["books"][str(X)]).count(0)
            counts["unanswered"] += sends - len(direct)
            if control == "spend" and pulse == 26:
                assert sends == len(direct) == (8 if order == ORDERS[0] else 7)
            # The original comparison was X's threshold 8. Identify its actual sender.
            turn, group, start, received = echo(row, flip)
            sent, yhit, low, hit, _ = direct[3]
            assert (turn, start, received) == (yhit, low, hit)
            assert sent >= 8 and max(d[0] for d in direct[:3]) < 8
            assert start == sent + 1
            counts["threshold"] += 1
            # At fixed common jobs the fourth job at 33358340 matters.
            shifted = control == "omitZ" or (
                order == ORDERS[1] and control in ("spend", "omitP")
            )
            assert group == 9 + shifted and start == 11 + int(shifted and pulse >= 18)
            if pulse == 18:
                assert turn == 8 and received == start + int(shifted and not flip)
            if control == "spend":
                gaps[order, flip, pulse] = [a - s for s, _, a, _, _ in direct]
            if len(direct) >= 8:
                s, _, a, _, stamp = direct[7]
                early = buyer_order(charts[flip], row)
                if stamp == 21:
                    assert pulse == 31 and a - s == 1 + early
                else:
                    assert a - s == {20: 1, 22: 2}[stamp]
                    if a - s != 1 + early:
                        counts["outside"] += 1
            if pulse == 31:
                # Y reads X's eighth direct payment at 20 and answers on 21.
                assert direct[7] == (
                    (22, 20, 23, 24 - flip, 21) if shifted else (23, 20, 25, 25, 21)
                )
                # W1's fourth payment and Y's eighteenth arrive in one intake
                # or in two. Check the intervening issues in X's own book.
                w = list(bytes.fromhex(row["books"][str(X)]))
                w = w[w.index(4) :]
                launch = [j for j, op in enumerate(w) if op == 0][7]
                other = 3 + 2 * flip
                assert w[:launch].count(4) == 17 and w[:launch].count(other) == 3
                if shifted:
                    assert w[launch : launch + 3] == [0, *sorted((other, 4))]
                else:
                    assert w[launch : launch + 5] == [0, 1, other, 2, 4]
                counts["eighth"] += 1
        contrasts = []
        for flip, pulse in product(range(2), range(16, 33)):
            left, right = (gaps[o, flip, pulse] for o in ORDERS)
            assert len(left) - len(right) == int(pulse == 26)
            for j, (x, y) in enumerate(zip(left, right), 1):
                counts["paired"] += 1
                if x != y:
                    contrasts.append((flip, pulse, j, x, y))
        assert contrasts == [(0, 31, 8, 2, 1), (1, 31, 8, 2, 1)]
    assert len(before) == 2 and {flip for flip, _ in before} == {0, 1}
    return dict(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
