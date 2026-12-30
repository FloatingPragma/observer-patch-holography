"""Match every relay's signed intervals and construct complete alternative event dates."""

from collections import defaultdict
from contextlib import redirect_stdout
from io import StringIO
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
CLOCK = HERE.parents[1]
R = run_path(str(CLOCK / "read.py"))
W, V, S, H, X, J = [R[k] for k in ("W", "V", "S", "H", "X", "J")]
PATH = tuple(R["SCIENCE"][3:])
ROOT = ("origin",)
UNIT = 8192


def load(f):
    return json.loads(gzip.decompress(f.read_bytes()))


def extract(row, lastbit=1):
    books = {}
    paid = defaultdict(list)
    heard = defaultdict(list)
    order = set()
    for key, raw in row["pages"].items():
        u = int(key)
        near, inc = row["charts"][key]
        page = bytes.fromhex(raw)
        events = []
        for i, b in enumerate(page):
            tag, code = divmod(b, 8)
            node = (u, page[: i + 1])
            if events:
                order.add((events[-1][-1], node))
            if code < 3:
                p, q = u, near[code]
                paid[p, q, tag].append(node)
            else:
                p, q = inc[code - 3], u
                heard[p, q, tag].append(node)
            events.append((p, q, tag, node))
        books[u] = events
    assert paid.keys() == heard.keys()
    tickets = {}
    for edge, heads in paid.items():
        tickets[edge] = list(zip(heads, heard[edge], strict=True))
    anchors = {}
    ht = st = 0
    for p, q, t, n in books[W]:
        if (p, q) == (H, W):
            ht += 1
            anchors[n] = UNIT * ht - UNIT // 8
        if (p, q) == (S, W):
            st += 1
            if st <= 15:  # S has fifteen independently funded full turns.
                anchors[n] = UNIT * st
    legs = []
    for a, b in zip(PATH, PATH[1:]):
        pairs = [
            (t, e)
            for (p, q, t), es in tickets.items()
            if (p, q) == (a, b) and t & (lastbit if a == S else 1)
            for e in es
        ]
        # On this clock the first last-payer mark tells the science registration.
        if not pairs:
            return books, order, tickets, anchors, []
        legs.append(min((e for _, e in pairs), key=lambda e: len(e[0][1])))
    return books, order, tickets, anchors, legs


def dates(edges):
    points = {k for i, j, d in edges for k in (i, j)}
    times = {k: 0 for k in points}
    for _ in range(len(points) + 1):
        updated = False
        for a, b, d in edges:
            t = times[a] + d
            if times[b] < t:
                times[b] = t
                updated = True
        if not updated:
            break
    else:
        raise AssertionError("Incompatible clock and order conditions.")
    assert all(times[b] >= times[a] + d for a, b, d in edges)
    base = times[ROOT]
    return {k: F(v - base, UNIT) for k, v in times.items()}


def match(a, b, tag):
    for h in PATH:
        k = str(h)
        assert a["charts"][k] == b["charts"][k] and a["pages"][k] == b["pages"][k]
    keys = set(a["pages"]) | set(b["pages"])
    assert {int(k) for k in keys if a["pages"].get(k) != b["pages"].get(k)} == {J, X}
    ba, _, t, _, legs = extract(a)
    bb, _, r, _, copied = extract(b)
    assert len(legs) == 9 and copied == legs
    assert [n for p, q, t, n in ba[J] if (p, q) == (X, J)] == []
    assert [t for p, q, t, n in bb[J] if (p, q) == (X, J)] == [tag]
    relay = list(zip([y for _, y in legs[:-1]], [x for x, _ in legs[1:]]))
    assert len(relay) == 8 and all(
        x[0] == y[0] and y[1].startswith(x[1]) for x, y in relay
    )
    for h in PATH:
        assert ba[h] == bb[h]


def joint(shots, collapse):
    edges = set()
    matched = []
    for row, lastbit in shots:
        _, loc, tickets, anchors, legs = extract(row, lastbit)
        assert len(legs) == 9
        anchors[legs[0][0]] = 8 * UNIT + UNIT // 2
        holds = list(zip([y for _, y in legs[:-1]], [x for x, _ in legs[1:]]))
        zero = set()
        if collapse == "transit":
            zero.update(legs)
        elif collapse == "hold":
            zero.update(holds)
            for a, b in holds:
                assert b[1].startswith(a[1])
                # Zero dwell also identifies any intervening local entries.
                for x, y in loc:
                    if x[0] == a[0] and len(a[1]) <= len(x[1]) < len(y[1]) <= len(b[1]):
                        zero.add((x, y))
        for a, b in loc | {p for ps in tickets.values() for p in ps}:
            edges.add((a, b, int((a, b) not in zero)))
        for a, b in zero:
            edges.add((a, b, 0))
            edges.add((b, a, 0))
        for node, value in anchors.items():
            edges.add((ROOT, node, value))
            edges.add((node, ROOT, -value))
        matched.append(legs)
    times = dates(edges)
    for (row, lastbit), legs in zip(shots, matched, strict=True):
        free = sum(times[b] - times[a] for a, b in legs)
        wait = sum(times[v] - times[u] for (_, u), (v, _) in zip(legs, legs[1:]))
        full = times[legs[-1][1]] - times[legs[0][0]]
        assert free + wait == full and full > 0
        if collapse == "transit":
            assert free == 0
        elif collapse == "hold":
            assert wait == 0
        else:
            assert free > 0 and wait > 0
        verify_identity(row, times, legs, free, wait, lastbit)
    return times


def verify_identity(row, date, legs, free, dwell, lastbit):
    books, _, tickets, _, _ = extract(row, lastbit)
    command = [
        pair for (p, q, tag), ps in tickets.items() if (p, q) == (W, V) for pair in ps
    ][-1]
    (ack,) = [
        pair
        for (p, q, tag), ps in tickets.items()
        if (p, q) == (V, W) and tag & 1
        for pair in ps
    ]
    w0, v0 = map(date.get, command)
    v1, w1 = map(date.get, ack)
    start, end = date[legs[0][0]], date[legs[-1][1]]
    a, b = v0 - w0, w1 - v1
    u, p = start - v0, v1 - start
    K, A = end - w0, w1 - w0
    ticks = [date[n] for f, t, _, n in books[W] if (f, t) == (S, W)]
    assert ticks[7] < w0 < v0 < start < v1 < w1 < ticks[8]
    assert ticks[12] == end and 0 < a + b < A < 1
    assert free == K - A / 2 + (p - u) / 2 - dwell - (a - b) / 2


def main():
    old = load(CLOCK / "books.json.gz")
    new = load(HERE / "books.json.gz")
    original = load(CLOCK.parents[3] / "books.json.gz")["preparations"]
    geometry = run_path(str(HERE.parent / "read.py"))
    with redirect_stdout(StringIO()):
        lengths = geometry["main"]()
    final = load(CLOCK / "final_contact/books.json.gz")
    for sense in ("-1", "1"):
        assert not set(map(str, PATH)).intersection(original[f"{sense}/caught"])
        trials = (
            (old[f"{sense}/direct/both-J"], old[f"{sense}/mirror/clock"], 3),
            (old[f"{sense}/direct/clock"], new[sense], 1),
        )
        for direct, reflected, tag in trials:
            match(direct, reflected, tag)
            shots = ((direct, 1), (reflected, 1))
            for collapse in ("transit", "hold", "ordinary"):
                assert len(joint(shots, collapse)) == 238
            # A strictly positive uniform-velocity realization on the measured
            # work lengths follows by moving each site's time origin. All other
            # transfers had at least 1 / UNIT of slack in the zero-transit limit.
            for width in (8, 9):
                d, r, _ = lengths[f"{width}/{sense}", 192]
                assert d[2] == r[2] and len(d[2]) == 9
                assert all(0 < n < 3 * 192 for n in d[2])
                k = F(1, 2**24)
                assert F(15, 7) < 2**2 and 2 * len(d[2]) * k < F(1, UNIT)
            print(
                "sense",
                sense,
                "X return mark",
                tag,
                "eight matched relay intervals; strictly feasible flight and dwell limits",
            )
        completed = [
            (row, 4)
            for key, row in final.items()
            if key.startswith(sense + "/") and "/clock/" in key
        ]
        assert len(completed) == 4
        for direct, reflected, _ in trials:
            completed.extend(((direct, 1), (reflected, 1)))
        for collapse in ("transit", "hold", "ordinary"):
            nodes = len(joint(completed, collapse))
            assert nodes == 415
            print("sense", sense, "eight-programme joint chart", collapse, nodes)
    print("Equal speed and sqrt(15/7) speed-ratio charts preserve all local intervals.")


if __name__ == "__main__":
    assert __debug__
    main()
