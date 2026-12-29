"""Price the signed launch and its next direction, then audit all 770-shot response columns."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[1]
CHARGE = HERE.parents[3] / "charge"
OLD = run_path(str(STATIC / "read.py"))


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def strip(book):
    return {
        h: bytes(w % 8 for w in bytes.fromhex(raw)).hex() for h, raw in book.items()
    }


def payment(book, chart):
    assert len(book) == 2 and all(len(raw) == 2 for raw in book.values())
    local = [(int(h), bytes.fromhex(raw)[0]) for h, raw in book.items()]
    (u, i), (v, j) = sorted(local, key=lambda t: t[1] % 8)
    assert i % 8 < 3 <= j % 8 < 6 and i // 8 == j // 8
    assert chart[str(u)][0][i % 8] == v and chart[str(v)][1][j % 8 - 3] == u
    return u, v, i


def read_bid(row, u, chart):
    price, book = row
    sender, v, raw = payment(book, chart)
    assert sender == u and 0 <= price <= 2
    return 2 - price, raw % 8


def face(ring, hand, chart):
    total = 0
    for j, u in enumerate(ring):
        prev = chart[str(u)][0].index(ring[j - 1])
        nxt = chart[str(u)][0].index(ring[(j + 1) % 6])
        total += int(prev < hand[u]) - int(nxt < hand[u])
    return total


def audit(row, sites, chart, i, regime, polarity, marked, q, offsets):
    ring = sites[:6]
    t, u = ring[i], ring[(i - 1) % 6]
    holes = set(row["holes"])
    stock = Counter(set(sites[:12]) - holes)
    stock.update(row["grants"])
    initial = {h: 2 for h in ring}
    if regime == "present":
        assert holes == {t, u} and len(row["grants"]) == 2
        initial[u] = 0
    else:
        assert (
            holes == set(chart[str(t)][0] + chart[str(u)][0])
            and len(row["grants"]) == 6
        )
    ready = initial.copy()
    ink = Counter({u: marked})

    def confirm(panel):
        assert set(map(int, panel)) == set(ring)
        for h in ring:
            holding, side = read_bid(panel[str(h)], h, chart)
            # The first price clips at 0 above two units. The books fix excess units.
            assert holding == min(2, stock[h]) and side == ready[h]
        return face(ring, ready, chart)

    panels = row["panels"]
    assert len(panels) == len(row["field"]) + 1
    f = confirm(panels[0])
    seam = 0
    for book, panel in zip(row["field"], panels[1:], strict=True):
        a, b, raw = payment(book, chart)
        assert raw % 8 == ready[a] and raw // 8 == ink[a] and stock[a] >= 2
        ink[b] |= ink[a]
        stock[a] -= 1
        stock[b] += 1
        ready[a] = (ready[a] + 1) % 3
        flow = int(b == ring[(ring.index(a) + 1) % 6]) - int(
            b == ring[ring.index(a) - 1]
        )
        nxt = confirm(panel)
        assert nxt - f == -flow
        f = nxt
        seam += int((a, b) == (u, t)) - int((a, b) == (t, u))
    assert seam == polarity and all(stock[h] == 1 for h in sites[:12])
    assert f - face(ring, initial, chart) == (-polarity if regime == "present" else 0)
    holding, side = read_bid(row["admitted"], t, chart)
    assert holding == 2 and side == ready[t]
    a, v, raw = payment(row["first"], chart)
    assert a == t and raw % 8 == side and raw // 8 == ink[t]
    assert raw // 8 == int(bool(marked) and polarity > 0)
    d = 1 if v == ring[(i + 1) % 6] else -1 if v == ring[(i - 1) % 6] else 0
    assert d == (1 if regime == "present" and polarity < 0 else -1)
    after, after_side = read_bid(row["after"][str(t)], t, chart)
    recipient, recipient_side = read_bid(row["after"][str(v)], v, chart)
    assert (after, after_side) == (1, (side + 1) % 3) and (
        recipient,
        recipient_side,
    ) == (2, ready[v])
    # Compare with the prepared, unlaunched copy. Only t's grant preceded service.
    if q.get(t, 0):
        assert q.get(v, 0) == 0
        inc = ((after - 1) * q[t] + offsets[t][after_side] - offsets[t][side]) % 3
        assert inc == q[t] and (recipient - 1) * q.get(v, 0) == 0
    return [ready[h] for h in ring] + [1] * 6, d


def verify_witness(witness, route, q, offsets, chart):
    watchers = set(route)
    assert (
        set(map(int, witness["before"])) == set(map(int, witness["after"])) == watchers
    )
    assert set(map(int, witness["book"])) == watchers
    words = {u: list(bytes.fromhex(witness["book"][str(u)])) for u in watchers}
    delta = Counter({route[0]: q[route[0]]})
    for u, v in zip(route, route[1:]):
        send = words[u].pop(0)
        receive = words[v].pop(0)
        assert send % 8 < 3 <= receive % 8 < 6 and send // 8 == receive // 8
        assert (
            chart[str(u)][0][send % 8] == v and chart[str(v)][1][receive % 8 - 3] == u
        )
        delta[u] -= q.get(v, 0)
        delta[v] += q.get(v, 0)
    assert not any(words.values())
    signed = {}
    for h in watchers:
        before, side = read_bid(witness["before"][str(h)], h, chart)
        after, turned = read_bid(witness["after"][str(h)], h, chart)
        assert before == 1 and after == 1 + int(h == route[-1])
        dates = witness["clocks"][str(h)]
        assert dates[1] - dates[0] == route[1:].count(h)
        zero = offsets.get(h, [0, 0, 0])
        signed[h] = ((after - before) * q.get(h, 0) + zero[turned] - zero[side]) % 3
        assert signed[h] == delta[h] % 3
    assert set(signed.values()) == {1, 2} and len(signed) == 3
    assert signed[route[-1]] == q[route[0]]
    return signed


def column(runs, source, hand, sites, incoming, outgoing):
    assert len(runs) == 770
    hand = hand.copy()
    initial = tuple(hand)
    visited = set()
    traffic = Counter()
    for shot in runs:
        k = tuple(hand)
        assert k not in visited
        visited.add(k)
        path = OLD["path_from_books"](
            shot, source, hand, range(12), sites, incoming, outgoing
        )
        traffic.update(zip(path, path[1:]))
    assert tuple(hand) == initial
    result = []
    for j in range(6):
        rim = j + 6
        assert (
            traffic[j, rim]
            == traffic[j, (j + 1) % 6]
            == traffic[j, (j - 1) % 6]
            == 3 * traffic[rim, j]
        )
        result.append(Fraction(traffic[j, rim], 770))
    return result


def main():
    data, orig = load(HERE / "books.json.gz"), load(STATIC / "books.json.gz")
    charge = load(CHARGE / "books.json.gz")
    q, offsets = run_path(str(CHARGE / "read.py"))["calibrate"](charge)
    sites, chart = data["sites"], data["chart"]
    assert sites == orig["sites"] and all(
        chart[h] == v for h, v in orig["chart"].items()
    )
    ring = sites[:6]
    assert [q.get(v, 0) for v in ring] == [0, 2, 0, 1, 0, 2]
    incoming = [chart[str(h)][1] for h in sites]
    outgoing = [
        [sites.index(v) if v in sites else None for v in chart[str(h)][0]]
        for h in sites
    ]
    assert len(data["rows"]) == 72 and len(data["cycles"]) == 18
    responses = {f: [[None] * 6 for _ in ring] for f in (-1, 0, 1)}
    fixed = {f: [[None] * 6 for _ in ring] for f in (-1, 0, 1)}
    assert len(data["fixed"]) == 15
    directed = {}
    for i, t in enumerate(ring):
        for regime in ("present", "restored"):
            for field in (-1, 0, 1):
                key = f"{i}/{regime}/{field}"
                first = None
                for marked in (0, 1):
                    row = data["rows"][f"{key}/{marked}"]
                    hand, d = audit(
                        row, sites, chart, i, regime, field, marked, q, offsets
                    )
                    directed[i, regime, field] = d
                    plain = strip(row["flight"])
                    if first is None:
                        first = plain
                    assert first == plain
                first = {str(sites.index(int(h))): v for h, v in first.items()}
                if regime == "restored":
                    assert (
                        hand == orig["initial"]
                        and first == orig["groups"][f"far/{i}"][0]
                    )
                    continue
                runs = data["cycles"][key]
                assert runs[0] == first and len(runs) == 770
                for j, value in enumerate(
                    column(runs, i, hand, sites, incoming, outgoing)
                ):
                    responses[field][j][i] = value
                if i == 3:
                    for j in range(6):
                        if j == i:
                            continue
                        held = data["fixed"][f"{field}/{j}"]
                        clean = strip(held["science"])
                        assert {
                            str(sites.index(int(h))): v for h, v in clean.items()
                        } == held["shots"][0]
                        signal = next(
                            x for x in bytes.fromhex(clean[str(sites[j])]) if x < 3
                        )
                        assert signal == hand[j]
                        for k, value in enumerate(
                            column(held["shots"], j, hand, sites, incoming, outgoing)
                        ):
                            fixed[field][k][j] = value
                    for k in range(6):
                        fixed[field][k][i] = responses[field][k][i]
    negative = [sites[i] for i in (1, 0, 6)]
    for marked in (0, 1):
        w = data["rows"][f"1/present/1/{marked}"]["three_sites"]
        assert verify_witness(w, negative, q, offsets, chart) == dict(
            zip(negative, (2, 1, 2))
        )
        ref = data["rows"][f"1/present/1/{marked}"]["flight"]
        assert all(ref[h].startswith(v) for h, v in w["book"].items())
    positive = [sites[i] for i in (3, 4, 5, 4)]
    plus = data["positive"]
    assert verify_witness(plus, positive, q, offsets, chart) == {
        sites[3]: 1,
        sites[4]: 1,
        sites[5]: 2,
    }
    archived = data["cycles"]["3/present/1"][9]
    assert all(
        archived[str(sites.index(int(h)))].startswith(v)
        for h, v in plus["book"].items()
    )
    _, prior, _ = OLD["read_archive"]("books.json.gz")
    for matrix in (*responses.values(), *fixed.values()):
        OLD["check_inverse"](matrix, range(6))
        assert matrix == prior["far"]
    for i in range(6):
        assert directed[i, "present", 1] - directed[i, "present", -1] == -2
        assert directed[i, "restored", 1] - directed[i, "restored", -1] == 0
    print(
        "25,410 static trials reproduce the far-boundary Green matrix with both translated and fixed pulse sites."
    )
    print(
        "Both signed preparations reverse the work payout in the same direction; the ternary increment stays at its source."
    )
    print(
        "After full turns the tagged first science payout reveals the seam history on each target; the work paths agree."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
