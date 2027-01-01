"""Withhold the buyer and verify carried reports from the ordinary causal paths."""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
tail, tick, journal = (R[k] for k in ("tail", "tick", "journal"))


def at_cut(row, u):
    return tick(journal(row, u)[row["cuts"][str(u)]])


def check_marks(row, paths, source, reader):
    """Allow every unobserved pre-cut report between zero and the source credit."""
    initial = credit = at_cut(row, source)
    bounds = defaultdict(lambda: (0, initial))
    bounds[source] = (credit, credit)
    output = []
    for path in paths:
        for u, v in zip(path, path[1:]):
            bounds[v] = tuple(map(max, bounds[u], bounds[v]))
            if v == source:
                credit += 1
                bounds[v] = (credit, credit)
            if v == reader:
                output.append(bounds[v])
    marks = R["stamps"](row, f"{reader}/{source}", reader)
    assert all(lo <= m <= hi for (lo, hi), m in zip(output, marks, strict=True))
    return [lo if lo == hi else None for lo, hi in output]


def local(row):
    # No run name, buyer, path, mark or receiver outcome enters this key.
    start = tail(row, 7)[:1]
    pilot = bool(start and start[0].get("grantsSincePrevious") == [1])
    book = tail(row, 52)
    i = next(i for i, e in enumerate(book) if e["kind"] == "credit")
    arrived, sent = book[i:i+2]
    assert tick(arrived) == 66 and sent["kind"] == "debit"
    peer = journal(row, 33)[0]["owner"]
    return pilot, arrived["peer"] == peer, sent["peer"] == peer


def two_doors(events):
    """Only 52's two gateway readings. Return (bearing, mark at 18, predictive)."""
    i, = [i for i, e in enumerate(events) if e["kind"] == "credit" and tick(e) == 66]
    a, b = events[i:i+2]
    assert b["kind"] == "debit" and tick(b) == 66
    return {(7, 7): (7, 141, True), (7, 0): (9, 140, True),
            (1, 7): (9, 139, False), (1, 0): (9, 139, False)}[a["gateway"], b["gateway"]]


def check(data, routes):
    full, coarse = defaultdict(list), defaultdict(set)
    proved = early_count = 0
    for label, rows in data.items():
        for key, row in rows.items():
            if at_cut(row, 18) != 103:
                continue
            pilot, inbound, outbound = local(row)
            first = tail(row, 18)[0]
            assert first["kind"] == "credit" and tick(first) == 104
            door, = [u for u in (7, 9) if first["peer"] == journal(row, u)[0]["owner"]]
            report = R["stamps"](row, "18/7", 18)[0]
            full[pilot, inbound, outbound].append((door, report))
            coarse[pilot, outbound].add((door, report))
            paths = routes[label][key]
            contact, stamp, early = two_doors(journal(row, 52))
            assert (contact, stamp) == (door, report)
            # Verify the direction of the dependency on ONE release. A start
            # at 52 during preparation is an issue, not its first new credit.
            u, v = (52, 18) if early else (18, 52)
            path = next(path for path in paths if 52 in path[1:] or 18 in path[1:])
            assert path.index(u, 1) < path.index(v, 1)
            early_count += early
            for source in (7, 33):
                result = check_marks(row, paths, source, 18)
                if pilot and inbound:
                    assert len(result) == 4 and None not in result
                    proved += 4
    assert sum(map(len, full.values())) == 18 and proved == 48
    assert coarse[True, True] == {(7, 141), (9, 139)}
    assert len(full) == 5 and early_count == 6
    for (pilot, inbound, outbound), values in full.items():
        prediction = (9, 139)
        if pilot and inbound:
            prediction = (7, 141) if outbound else (9, 140)
        assert set(values) == {prediction}
        print((pilot, inbound, outbound), len(values), "cases give", prediction)
    print("52 alone identifies all 18 answers, six before the reading and twelve after")
    print(proved, "reports fixed by common ordinary paths for every allowed initial maximum")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    R["main"](check)
