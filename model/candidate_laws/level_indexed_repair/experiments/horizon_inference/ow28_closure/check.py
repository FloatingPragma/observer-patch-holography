"""Pure-Python checks of the received records and the narrowly specified code bounds."""

from collections import Counter, deque
from fractions import Fraction
import gzip
import json
from math import log, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
P = Fraction(1631, 1000)


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def descendant_diameter():
    # Ordered children as screen._refine, using exact planar integer coordinates.
    side = 64
    triangles = [((0, 0), (side, 0), (0, side))]

    def midpoint(a, b):
        return tuple((x + y) // 2 for x, y in zip(a, b))

    for _ in range(6):
        children = []
        for a, b, c in triangles:
            x, y, z = midpoint(a, b), midpoint(b, c), midpoint(c, a)
            children.extend([(a, x, z), (b, y, x), (c, z, y), (x, y, z)])
        triangles = children
    width = len(triangles)
    others = {}
    adjacent = [[] for _ in triangles]
    for h, (a, b, c) in enumerate(triangles):
        for e in ((a, b), (b, c), (c, a)):
            edge = tuple(sorted(e))
            if edge in others:
                u = others.pop(edge)
                adjacent[h].append(u)
                adjacent[u].append(h)
            else:
                others[edge] = h
    distance = {width - 1: 0}
    q = deque(distance)
    while q:
        h = q.popleft()
        for v in adjacent[h]:
            if v not in distance:
                distance[v] = distance[h] + 1
                q.append(v)
    assert len(distance) == width == 4096 and len(others) == 3 * side
    # At most seven protected triangles; this holds for every residue offset.
    least = min(len(range(i, width, 257)) for i in range(257))
    assert least == 15 and least > 7
    return 2 * max(distance.values())


def fixed_traffic(incoming, total):
    # Opening labels; 5 threshold positions per inbound door; 10 original/ack rows.
    r = sum(incoming)
    plain = 32 * prod((k + 1) ** 5 for k in incoming)
    public = plain * (1 + r * total) ** 10
    return plain, public


def bound202():
    # Independently bound every possible placement of hands on a fixed opening graph.
    d = descendant_diameter()
    assert d == 168
    triangles = 20 * 4**202
    m = 2 * triangles
    # Ended credit, payment and total journal length; no extra grants.
    q = 2 * d * 3**d
    r = 3 * q + 2
    length = 2 * r
    alphabet = 193 * (1 + r) * 13
    # Integer upper bound on log(code count), using log(2)<7/10.
    nats = Fraction(7, 10) * (
        12 + length * alphabet.bit_length() + 10 * (1 + m * r * r).bit_length()
    )
    target = P * triangles / 4
    assert nats < 6 * 10**85 < target
    print(
        f"One public lifetime journal, arbitrary hands: < {float(nats):.5g} nats; whole-screen comparison {float(target):.6g}."
    )
    # Optional sharper estimate on ONE fixed unlabelled traffic stream: suppress
    # unknown hands. Use the maximum-principle credit bound already proved above.
    upper = 32 * (1 + r) ** 15 * (1 + r * m * r) ** 10
    assert upper.bit_length() * Fraction(7, 10) < target
    return nats


def run():
    books = load("books.json.gz")
    for key, row in books.items():
        m = row["active"]
        paid = bytes.fromhex(row["caller"])
        groups = Counter((w & 7) for w in paid if w & 7 >= 3)
        by_door = [n for _, n in row["incoming"]]
        assert sum(by_door) == row["lastCredit"] == sum(groups.values())
        for i, n in enumerate(by_door):
            masks = [w >> 3 for w in paid if w & 7 == i + 3]
            assert len(masks) == n and all(a | b == b for a, b in zip(masks, masks[1:]))
        full = row["observers"][str(row["lastCredit"])]
        assert full["seenRegisters"] == row["component"] == m
        assert full["seenTriangles"] == m // 2 and 0 < full["lastReceiptSeen"] < m
        assert all(
            v["seenRegisters"] == sum(v["completionByHop"].values())
            for v in row["observers"].values()
        )
        plain, public = fixed_traffic(by_door, row["allCredits"])
        print(
            key,
            m,
            full["lastReceiptSeen"],
            round(log(plain), 2),
            round(log(public), 2),
            float(P * row["cells"] / 4),
        )
    assert [
        books[f"{level}/4/1477"]["observers"][
            str(books[f"{level}/4/1477"]["lastCredit"])
        ]["lastReceiptSeen"]
        for level in range(5)
    ] == [3, 90, 305, 1196, 2731]
    spot = books["2/4/1477"]["spot"]
    assert (spot["home"], spot["lastSourceCredit"], spot["sourceLifetime"]) == (
        585,
        2752,
        2753,
    )
    for k, arm in spot["arms"].items():
        words = bytes.fromhex(arm["caller"])
        marks = [w >> 3 for w in words if w & 7 >= 3]
        assert next((i for i, v in enumerate(marks, 1) if v), None) == (
            2502 if k == "2752" else None
        )
    late = load("late.json.gz")
    assert late["addedGrantsAt0"] == 1
    assert [x["source"][1] for x in late["events"]] == list(range(2749, 2754))
    assert [x["source"][3] for x in late["events"]] == [590, 488, 624, 590, 488]
    assert [x["at0"][1] if x["at0"] else None for x in late["events"]] == [2502] * 4 + [
        None
    ]
    assert late["firstLateReceipt"] == [5015, 2506, 3, 7, 839, 31]
    assert late["lastIssuingPartner"] == [5031, 2514, 2, 0, 839, 31]

    def raw_event(tape, home, event):
        page, credit, op, peer, ordinal, payload = event
        prefix = bytes.fromhex(tape)[:page]
        assert len(prefix) == page and prefix[-1] == 8 * payload + op
        assert sum((w & 7) >= 3 for w in prefix) == credit
        assert sum((w & 7) == op for w in prefix) == ordinal
        near, priority = late["localPorts"][str(home)]
        assert (near + priority)[op] == peer

    source = late["source"]
    witnesses = late["originalWitnesses"]
    for event in late["events"]:
        issue, receipt = event["source"], event["receipt"]
        raw_event(witnesses[str(source)], source, issue)
        raw_event(witnesses[str(issue[3])], issue[3], receipt)
        assert issue[4:] == receipt[4:] and receipt[3] == source
        if event["at0"]:
            raw_event(late["out0"], 0, event["at0"])
    raw_event(late["out0"] + late["continued0"], 0, late["firstLateReceipt"])
    raw_event(late["lastIssuerBook"], 7, late["lastIssuingPartner"])
    assert late["sourceIssuesInLatePast"] == [late["events"][-1]["source"]]
    bound202()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    run()
