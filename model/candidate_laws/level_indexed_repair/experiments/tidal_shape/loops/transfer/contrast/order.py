"""What the three observers can distinguish before the next receipt at 75."""

from collections import defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "peer.py"))
A = P["ANS"]
HOMES = (54, 75, 81)
TAGS = ("12-50", "25-50", "27-50")


def archive():
    raw = decompress((HERE / "order.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "e74d62600d92afddaa5103321c60bee7adbcd879b38f5129ba282c19b886f11c"
    third, traces = json.loads(raw)
    assert third.keys() == {"C/"+tag for tag in TAGS}
    assert traces.keys() == {arm+"/"+tag for arm in "ABC" for tag in TAGS}
    rows, second, *_ = A["archive"]()
    first = P["READER"]["archive"]()
    for arm in "ABC":
        source = rows[A["LAB"]["LAB"]["SOURCE"][arm]]
        for tag in TAGS:
            if arm == "A":
                case = first[tag][1]
            elif arm == "B":
                case = second["B/0/02/"+tag]
            else:
                case = third["C/"+tag]
            data = A["panel"](rows, arm+"/0/02/"+tag, case)
            yield arm, tag, data, traces[arm+"/"+tag], source


def ancestry(pred):
    """Vector of signed prefix lengths in the causal past, including the entry."""
    successors = defaultdict(list)
    needed = {}
    for y, parents in pred.items():
        needed[y] = len(parents)
        for x in parents:
            successors[x].append(y)
    order = [x for x in pred if not needed[x]]
    past = {}
    homes = HOMES + (112,)
    for y in order:
        counts = [0]*len(homes)
        for x in pred[y]:
            counts = list(map(max, counts, past[x]))
        u, i = y
        if u in homes:
            k = homes.index(u)
            assert counts[k] == i
            counts[k] = i+1
        past[y] = tuple(counts)
        for z in successors[y]:
            needed[z] -= 1
            if not needed[z]:
                order.append(z)
    assert len(order) == len(pred)
    return order, past


def snapshot(w, past, end):
    return tuple(tuple((w[u][i], past[u, i][:3]) for i in range(size))
                 for u, size in zip(HOMES, past[end][:3], strict=True))


def registered(w, past, source, traces):
    """Compare registered credit numbers against every post-cut causal path."""
    offsets = {u: source["start"][str(u)][0] for u in HOMES + (112,)}
    credits = {}
    receipts = {}
    for u, first in offsets.items():
        credits[u] = [first]
        for i, (incoming, _) in enumerate(w[u]):
            credits[u].append(credits[u][-1]+incoming)
            if incoming:
                receipts[u, credits[u][-1]] = (u, i)
    marks = {}
    for u, v in ((112, 75), (112, 81), (54, 75), (54, 81)):
        for home, peer in ((u, v), (v, u)):
            series = traces[f"{home}-{peer}"]
            assert len(series) == credits[home][-1]-offsets[home]
            for j, reading in enumerate(series, offsets[home]+1):
                end = receipts[home, j]
                n = past[end][(HOMES+(112,)).index(peer)]
                # The opening can leave a mark below the initial credit.
                assert max(reading, offsets[peer]) == credits[peer][n]
                marks[home, j, peer] = reading
    return marks, receipts


def timing(data, n, full=True):
    """Eliminate prices without dividing by the price of any particular contact."""
    w, _, rc, _ = data
    links = sorted((x, y) for x, y in A["past"](data, (54, 79))
                   if {81, 112}.isdisjoint((x[0], y[0])))

    def kind(x):
        pay = P["payers"](w, x)
        return (x[0], *pay) if full else (x[0], len(pay), pay[-1])

    types = {(x, y): kind(x) for x, y in links}
    path, root, basis = A["HAND"]["forest"](w, links, types=types, handling=False)
    add = A["add"]

    def span(home, left, right):
        x, y = rc[home, left], rc[home, right]
        assert root[x] == root[y]
        return add(path[y], path[x], -1)

    def fixed(row):
        return not A["reduce"](row, basis)

    assert all(P["payers"](w, rc[54, i]) == (75,) for i in (55, 63, 79))
    residual = add(span(54, 55, 79), span(54, 55, 63), -n, 8)
    return fixed, residual, span, links


def handling(data, arm, tag, full):
    w, _, rc, _ = data
    add = A["add"]
    fixed, residual, span, links = timing(data, 36 if tag == "25-50" else 35, full)
    expected = arm in "AC" and (tag == "25-50" or (not full and tag == "27-50"))
    assert fixed(residual) == expected
    if not full or arm == "B":
        return

    assert all(P["payers"](w, rc[54, i]) == (75,) for i in (68, 71, 74))
    earlier = add(span(54, 71, 74), span(54, 68, 71), -1)
    assert fixed(earlier) == (tag != "27-50")
    assert fixed(add(residual, earlier, -8)) == (tag != "12-50")
    if tag != "27-50":
        return

    # Compare two echoes. The launch kinds match, as do the return kinds.
    for i, j, pay in ((150, 216, (5, 7)), (153, 219, (3, 7))):
        assert (rc[7, i], rc[0, j]) in links and (rc[0, j], rc[7, i+1]) in links
        assert P["payers"](w, rc[7, i]) == (16,)
        assert P["payers"](w, rc[7, i+1]) == (0,)
        assert P["payers"](w, rc[0, j]) == pay
    echo = add(span(7, 153, 154), span(7, 150, 151), -1)
    delta = {(-1, 0, 3, 7): 1, (-1, 0, 5, 7): -1}
    assert fixed(add(echo, delta, -1)) and fixed(add(earlier, delta, -1))


def check(arm, tag, data, traces, source):
    w, pred, rc, edges = data
    order, past = ancestry(pred)
    marks, receipts = registered(w, past, source, traces)
    answer = marks[112, 33, 75]
    heard = marks[75, 90, 112]
    assert answer in (81, 83) and heard in (35, 36)
    assert (answer >= 83) == (heard == 36)
    assert marks[81, 49, 112] == 34
    assert marks[54, 79, 75] == 90
    expected = 48 if answer >= 83 else 54
    assert w[75][receipts[75, 91][1]] == (1, expected)
    exception = (arm, tag) == ("B", "12-50")
    assert (answer >= 83) == (tag != "25-50" and not exception)
    assert (rc[54, 55], rc[81, 34]) in edges
    assert P["payers"](w, rc[81, 34]) == (54, 112)
    A["possible"](data)
    if exception:
        assert P["LAB"]["outcome"](data) == (52, (108, 112))
        assert (81, 51) not in rc
        subset = sorted((x, y) for x, y in A["past"](data, (54, 79))
                        if {81, 112}.isdisjoint((x[0], y[0])))
        for signed, long_span in ((False, 35), (True, None)):
            read, _ = A["price"](w, rc, subset, signed)
            assert (read(54, 55, 63), read(54, 55, 79)) == (8, long_span)
    else:
        direct, adjusted, _, _ = P["peer"](data)
        assert direct == (8, 35 if answer >= 83 else 36)
        assert adjusted == ((8, None) if arm == "B" else direct)

    for full in (False, True):
        handling(data, arm, tag, full)
    stops = [rc[54, 79], rc[75, 90], rc.get((81, 51))]

    def view(x):
        if x is None:
            return None
        raw = tuple((u, i, v, mark) for (u, i, v), mark in marks.items()
                    if u in HOMES and v in HOMES
                    and receipts[u, i][1] < past[x][HOMES.index(u)])
        return snapshot(w, past, x), raw

    return tuple(map(view, stops)), order, past


def run():
    periods = run_path(str(HERE / "periods.py"))
    seen = defaultdict(list)
    for arm, tag, data, traces, source in archive():
        views, order, past = check(arm, tag, data, traces, source)
        periods["check"](data, order, past, (arm, tag) != ("B", "12-50"))
        seen[arm].append(views)
    for arm in "AC":
        assert all(len(set(column)) == 1 for column in zip(*seen[arm], strict=True))
    assert all(len(set(column)) == 3 for column in zip(*seen["B"], strict=True))
    print("Nine next payers. Eight matched meetings. Six ratios survive width handling.")
    print("Four survive width and last payer. With full lists two hold and two require a correction.")
    print("Three clocks. Order infimum 1/306. Ratio infima 231/626 and 7/18.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
