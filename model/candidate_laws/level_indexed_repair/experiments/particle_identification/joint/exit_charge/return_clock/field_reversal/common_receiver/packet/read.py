"""Independently reconstruct joined pages, task costs and both ends of the native flight."""

from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
from itertools import permutations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def ticket(frame, roster):
    if not frame:
        return None
    words = {int(u): bytes.fromhex(data) for u, data in frame.items()}
    assert len(words) == 2 and all(len(data) == 1 for data in words.values())
    ((u, word),) = [(u, data[0]) for u, data in words.items() if data[0] % 8 < 3]
    d = word % 8
    v = roster[u][0][d]
    assert words[v] == bytes([(word & ~7) + 3 + roster[v][1].index(u)])
    return u, v, d, word >> 3


def assay(rows, roster, u):
    spent, costs = 0, []
    for status, frame in rows:
        if status == 8:
            assert not frame
            spent += 1
        else:
            sent, _, door, _ = ticket(frame, roster)
            assert status == 0 and sent == u
            costs.append((door, spent))
    assert len(costs) == 3
    hand, first = costs[0]
    assert costs == [((hand + i) % 3, first + i) for i in range(3)]
    return 2 - first, hand


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    r, m = data["ring"], data["rim"]
    a, b = r[2:4]
    x, y = data["field"]
    roster = {int(k): v for k, v in data["roster"].items()}
    assert set(r + m + [x, y]) <= roster.keys()
    arrangements = {"".join(map(str, p)): p for p in permutations((1, 2, 4))}
    arrangements.update({"reference": (0, 0, 0), "none": (0, 0, 0), "two": (0, 2, 4)})
    modes = ("off", "near", "away")
    cases = data["cases"]
    assert set(cases) == {
        f"{label}/{mode}/{order}"
        for label in arrangements
        for mode in modes
        for order in ("pn", "np", "p", "n")
        if len(order) == 2 or (label, mode) == ("124", "off")
    }
    prefixes, packets, counts, decoded = {}, {}, Counter(), []
    q = dict(
        zip(
            r + m,
            [F(1, 3)] * 3 + [F(-1, 3)] * 3 + [1, F(1, 3), 1, -1, F(-1, 3), -1],
            strict=True,
        )
    )

    def inventory(u, reading):
        stock, hand = reading
        return stock * q[u] + sum(q[u] - q[v] for v in roster[u][0][:hand])

    for key, row in cases.items():
        label, mode, order = key.split("/")
        anchor, positive, negative = arrangements[label]
        mask = defaultdict(int, {a: anchor, r[1]: positive, r[4]: negative})
        pages = defaultdict(dict)
        receipts, issued = Counter(), Counter()
        before_book, decoded_events = [], []
        source_paths = {"p": r[:3], "n": [r[5], r[4], b, a]}
        stage_index = {"first": len(source_paths[order[0]]) - 1}
        if len(order) == 2:
            stage_index["second"] = (
                stage_index["first"] + len(source_paths[order[1]]) - 1
            )
        crossing = row["at"]
        stage_index.update(before=crossing, after=crossing + 1, next=crossing + 2)
        if len(order) == 2:
            stage_index["echo"] = crossing + 5
        assert row["pages"].keys() == stage_index.keys()
        packet = None
        for n, (grants, frame) in enumerate(row["events"], 1):
            t = ticket(frame, roster)
            decoded_events.append(t)
            if t is not None:
                u, v, door, bits = t
                assert u in roster and v in roster and bits == mask[u]
                receipts[v] += 1
                issued[u, v] += 1
                carried = (bits, tuple(sorted(pages[u].items())))
                if b in (u, v) and n <= crossing:
                    before_book.append((u, v, issued[u, v], door, *carried))
                if n == crossing + 1:
                    assert (u, v, door, issued[u, v]) == (a, b, 0, 1)
                    packet = (carried, receipts[b], issued[u, v])
                joined = mask[v] | bits
                if joined != mask[v] and joined.bit_count() == 2:
                    assert joined not in pages[v]
                    pages[v][joined] = (v, receipts[v])
                mask[v] = joined
                for pair, original in pages[u].items():
                    pages[v].setdefault(pair, original)
            for stage, end in stage_index.items():
                if n != end:
                    continue
                for station, (bits, entries, known) in row["pages"][stage].items():
                    u = int(station)
                    assert mask[u] == bits and pages[u] == {
                        int(k): tuple(z) for k, z in entries.items()
                    }
                    assert known == [0, 0]
        j = 0
        for branch in order:
            path = source_paths[branch]
            assert [t[:2] for t in decoded_events[j : j + len(path) - 1]] == list(
                zip(path, path[1:])
            )
            assert decoded_events[j][3] == 0
            assert row["events"][j][0] == [path[0]]
            assert all(not ev[0] for ev in row["events"][j + 1 : j + len(path) - 1])
            j += len(path) - 1
        if len(order) == 1:
            assert decoded_events[crossing:] == [None, None]
            continue
        end = y if mode == "near" else r[4]
        assert decoded_events[crossing + 1][:2] == (b, end)
        assert decoded_events[-1][:3] == (a, b, 0) and issued[a, b] == 2
        assert [ev[0] for ev in row["events"][-3:]] == [[a] * 3, [], []]
        assert [t[0] for t in decoded_events[-3:]] == [a] * 3
        if mode == "off":
            assert j == crossing
        else:
            assert decoded_events[j][:2] == ((y, x) if mode == "near" else (x, y))
            assert row["events"][j][0] == [decoded_events[j][0]] * 2
            assert row["events"][j + 1][0] == [y]
        assert packet is not None
        raw, clock, ordinal = packet
        assert clock == 2 + int(mode == "near")
        assert prefixes.setdefault((label, mode), before_book) == before_book
        packets[label, mode, order] = packet
        paid = row["prices"]
        if label == "124":
            readings = {
                stage: {u: assay(panel[str(u)], roster, u) for u in (a, b)}
                for stage, panel in paid.items()
            }
            assert all(
                readings[stage][a][0] == stock
                for stage, stock in (
                    ("first", 1),
                    ("second", 2),
                    ("before", 2),
                    ("after", 1),
                )
            )
            first = readings["first"]

            def regional(stage):
                return sum(
                    inventory(u, readings[stage][u]) - inventory(u, first[u])
                    for u in (a, b)
                )

            signed = F(1 if order[-1] == "p" else -1, 3)
            assert all(
                regional(stage) == signed for stage in ("second", "before", "after")
            )
            assert inventory(b, readings["after"][b]) - inventory(
                b, readings["before"][b]
            ) == F(-1, 3)
        before = row["pages"]["before"][str(b)]
        after = row["pages"]["after"][str(b)]
        if anchor:
            assert raw[0] == 7 and before == [negative, {}, [0, 0]]
            assert len(raw[1]) == 1
            ((pair, original),) = raw[1]
            assert original == (a, 1) and after == [7, {str(pair): [a, 1]}, [0, 0]]
            # B compares its own previous incoming mark with the newly
            # delivered pair. This decision never reads the nominal bit name.
            answer = "p" if pair & before[0] else "n"
            assert answer == order[-1]
            decoded.append(answer)
            assert row["pages"]["next"][str(end)] == after
            assert row["pages"]["echo"][str(a)] == row["pages"]["echo"][str(b)] == after
        elif label == "two":
            assert raw == (6, ((6, (a, 2)),)) and after == [
                6,
                {"6": [b, clock]},
                [0, 0],
            ]
        else:
            assert raw == (0, ()) and after == [0, {}, [0, 0]]
        counts[label] += 1

    for label, bits in arrangements.items():
        for mode in modes:
            pn, np = (packets[label, mode, order] for order in ("pn", "np"))
            assert pn[1:] == np[1:] and pn[0][0] == np[0][0]
            assert (pn[0][1] != np[0][1]) == bool(bits[0])
    assert len(decoded) == 36 and set(counts.values()) == {6}
    print(
        "36/36 second branches read from B’s independently matched clock and newly delivered original."
    )
    print(
        "18 tag, anchor and reference controls give indistinguishable complete incident packets."
    )
    print(
        "Both single grants stop at A. A fresh three-grant turn repeats the page after the original has left."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
