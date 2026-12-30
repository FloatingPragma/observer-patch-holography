"""Test a common acknowledgement cut against the product preparation and its controls."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import isclose, log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
H, G, load = P["H"], P["G"], P["GET"]
KEYS = G["KEYS"]
CUTS = (17, 18, 19, 20, "ack")


def pasts(report, panel, end):
    """Include the observed receipt and close under local order and paired tickets."""
    req = report["request"]
    books = H["J"]["tapes"]([*report["frames"], req["first"], req["pooled"]])
    roster, z = panel["roster"], panel["z"]
    H["J"]["paired"](books, roster)
    issued, received, marks, preceding = {}, {}, {}, {}
    for home, word in books.items():
        counts = Counter()
        credit = 0
        for i, raw in enumerate(word):
            tag, op = divmod(raw, 8)
            incoming = op >= 3
            peer = roster[str(home)]["incoming" if incoming else "doors"][op % 3]
            door = (peer, home) if incoming else (home, peer)
            counts[door] += 1
            node = (home, i)
            preceding[node] = [(home, i - 1)] if i else []
            if peer is not None:
                index = (*door, counts[door])
                (received if incoming else issued)[index] = (node, tag)
            if incoming:
                credit += 1
                if home == z:
                    marks[credit] = node
    for ticket, (node, tag) in received.items():
        start, sent_tag = issued[ticket]
        assert tag == sent_tag
        preceding[node].append(start)
    assert max(marks) == end
    result = {}
    for cut in CUTS:
        target = marks[end if cut == "ack" else cut]
        todo = [target]
        seen = set()
        while todo:
            node = todo.pop()
            if node not in seen:
                seen.add(node)
                todo.extend(preceding[node])
        lengths = Counter(home for home, i in seen)
        assert all(i < lengths[home] for home, i in seen)
        result[cut] = {home: books[home][:n] for home, n in lengths.items()}
    return result


def geometry(survey, regional):
    chart, vertices = regional["roster"], regional["landmarks"]

    def count(book):
        return G["SURVEY"]["compare_books"](book, survey["local"], chart, vertices)

    idle = count(survey["empty"])
    cols = {}
    for buyer in vertices:
        paid = count(survey["columns"]["96"][str(buyer)])
        cols[buyer] = {h: paid[h] - idle[h] for h in vertices}
    edges = tuple(
        cols[a][a] + cols[b][b] - cols[a][b] - cols[b][a]
        for a, b in combinations(vertices, 2)
    )
    assert edges == G["AT_20"]["5", 96]
    return G["geometry"](edges, 96)[:2]


def partition(words):
    return tuple(
        tuple(j for j, other in enumerate(words) if other == word)
        for i, word in enumerate(words)
        if word not in words[:i]
    )


def inventories(prefix):
    return Counter((h, byte) for h, word in prefix.items() for byte in word)


def mixed_counts(bills):
    by_key = {k: tuple(table[k] for table in bills) for k in set().union(*bills)}
    return {k: a - b - c + d for k, (a, b, c, d) in by_key.items() if a - b - c + d}


def outgoing(bill, station=None):
    return sum(
        n
        for (h, raw), n in bill.items()
        if raw % 8 < 3 and (station is None or h == station)
    )


def group_law(groups, probabilities):
    return [sum(probabilities[j] for j in group) for group in groups]


def main():
    data = load(HERE.parent / "books.json.gz")
    new = load(HERE / "books.json.gz")
    panel = load(H["JOBS"] / "jobs.json.gz")["5"]
    regional = load(G["HERE"] / "books.json.gz")["5"]
    vertices = regional["landmarks"]
    assert vertices == [panel["z"], *panel["roster"][str(panel["z"])]["doors"]]
    assert set(new) == set(data["specimens"])
    observations, positions, surveyed = {}, {}, []
    for name, case in data["specimens"].items():
        bits, end, *_ = H["read_specimen"](name, case["report"], panel)
        paid = new[name]
        sender, receiver, debit, credit, _, arrived = paid["ticket"]
        assert (int(sender), int(receiver), arrived) == (panel["ack"], panel["z"], end)
        req = case["report"]["request"]
        prefix = H["J"]["tapes"]([req["first"], req["pooled"]])
        assert paid["prefix"] == {str(h): word.hex() for h, word in prefix.items()}
        assert (prefix[int(sender)][-1], prefix[int(receiver)][-1]) == (debit, credit)
        assert debit // 8 == credit // 8
        positions[name] = 2 * bits[0] + bits[1]
        observations[name] = pasts(case["report"], panel, end)
        surveyed.append(geometry(paid["survey"], regional))
    assert len(set(surveyed)) == 1
    area, volume = surveyed[0]

    full, single = ((0,), (1,), (2,), (3,)), ((0, 1, 2, 3),)
    expected = [single, ((0, 1), (2, 3)), ((0,), (1,), (2, 3)), full, full]
    groups = {}
    bills = {}
    for mode in ("EE", "LL"):
        for k, cut in enumerate(CUTS):
            past = [observations[f"{key} {mode}"][cut] for key in KEYS]
            words = [tuple(t.get(h, b"") for h in vertices) for t in past]
            groups[mode, cut] = partition(words)
            assert groups[mode, cut] == (expected[k] if mode == "EE" else single)
            if mode == "EE" and cut == 20:
                assert all(partition([w[j] for w in words]) != full for j in range(4))
                for i, word in enumerate(words):
                    assert (word[3][37] % 8 >= 3, word[1][41] % 8 >= 3) == divmod(i, 2)
            bills[mode, cut] = [inventories(t) for t in past]
    before, early, terminal = (bills["EE", cut] for cut in (17, 20, "ack"))
    assert [outgoing(b) for b in before] == [1443] * 4
    assert [outgoing(b) for b in early] == [1482, 1500, 1494, 1512]
    assert [
        outgoing(b, panel["ack"]) - outgoing(a, panel["ack"])
        for a, b in zip(before, early, strict=True)
    ] == [2, 0, 0, 0]
    differences = mixed_counts(early)
    assert len(differences) == 9 and len({h for h, _ in differences}) == 3
    assert [outgoing(b) for b in terminal] == [1482, 1503, 1497, 1518]
    assert not mixed_counts(terminal)
    assert [outgoing(b) for b in bills["LL", "ack"]] == [1482] * 4
    print("EE Z[20] has nine unbalanced issue/receipt categories at three stations.")
    print(
        "EE acknowledgement has zero unbalanced categories throughout the recorded causal past."
    )
    probability = {}
    for arm, n in (("product", 32), ("direct", 16), ("crossed", 16)):
        counts = Counter(
            positions[name]
            for slot in data["paths"].values()
            for name in slot[arm]
            if name.endswith(" EE")
        )
        assert counts.total() == n
        p = [Fraction(counts[j], n) for j in range(4)]
        t = {
            "direct": Fraction(7, 8),
            "crossed": Fraction(1, 8),
            "product": Fraction(1, 2),
        }[arm]
        assert tuple(p) == H["paired_law"](t)
        probability[arm] = p
        ref = probability["product"]
        information = H["kl"](p, ref)
        for cut, factor in zip(CUTS, (0, 0, 0.5, 1, 1), strict=True):
            groups_at_cut = groups["EE", cut]
            measured = H["kl"](
                group_law(groups_at_cut, p), group_law(groups_at_cut, ref)
            )
            assert isclose(measured, factor * information, abs_tol=1e-15)
        assert sum(outgoing(b) * x for b, x in zip(terminal, p, strict=True)) == 1500
        print(
            arm,
            "acknowledgement counts",
            list(counts[j] for j in range(4)),
            "KL against product",
            round(information, 9),
            "mean causal sends",
            1500,
        )

    for arm in ("direct", "crossed"):
        p, ref = probability[arm], probability["product"]
        pooled = [(a + 2 * b) / 3 for a, b in zip(p, ref, strict=True)]
        assert all((48 * x).denominator == 1 for x in pooled)
        gain = H["entropy"](pooled) - H["entropy"](p)
        slope = -sum(float(b - a) * log(a) for a, b in zip(p, ref, strict=True))
        assert isclose(slope, (3 / 8) * log(7)) and isclose(gain, 0.2847930769015454)
    print("Ack work boundary area", round(area, 8), "volume", round(volume, 8))
    print(
        "Appending all 32 measured product entries to either correlated set of 16 gains",
        round(gain, 9),
        "nats at unchanged work area and volume.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
