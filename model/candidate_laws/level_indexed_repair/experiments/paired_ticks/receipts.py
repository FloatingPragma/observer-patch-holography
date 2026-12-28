"""Audit one- and two-grant clock readouts from the frozen Level 1 books."""

import gzip
import json
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).parent
PIN = "dbde4608fe086d938e735e49a712517be4ac36d4261420df7cf6212123cb9d99"


def load():
    raw = (HERE / "pairs.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    return json.loads(gzip.decompress(raw))


def follow(bank, row):
    """Match original words, then reconstruct both regular reports from payments."""
    chart = bank["near"]
    cursor = [iter(bytes.fromhex(w)) for w in row["words"]]
    credit = bank["credit"][:]
    debit = bank["debit"][:]
    sent = [r[:] for r in bank["sent"]]
    marks = [r[:] for r in bank["known"]]
    events = defaultdict(list)
    path = []
    u = row["src"]
    while True:
        word = next(cursor[u])
        slot = word % 8
        assert slot < 3 and word // 8 == 31
        v = chart[u][slot]
        sent[u][slot] += 1
        debit[u] += 1
        data = (
            u,
            v,
            slot,
            sent[u][slot],
            word // 8,
            tuple(bank["page"][u]),
            tuple(marks[u]),
            credit[u],
            debit[u] + credit[u],
        )
        events[u].append(data)
        if v == bank["sink"]:
            break
        got = next(cursor[v])
        assert got // 8 == word // 8 and 3 <= got % 8 < 6
        assert sorted(chart[v])[got % 8 - 3] == u
        events[v].append(data)
        path.append(v)
        credit[v] += 1
        marks[v] = [max(a, b) for a, b in zip(marks[u], marks[v])]
        if v in (0, 7):
            marks[v][int(v == 7)] = credit[v]
        u = v
    assert all(next(q, None) is None for q in cursor)
    assert marks == row["known"]
    return path, events


def positions(path, site):
    return [k for k, s in enumerate(path, 1) if s == site]


def crossing(bank, paths, reports):
    a, b = (bank["records"][s] for s in (42, 82))
    one, two = (paths[s] for s in (42, 82))
    for site in [98, 99, 104, 105]:
        assert a["words"][site] == b["words"][site]
        assert one[1][site] == two[1][site]
        assert [x for x in one[0] if x // 2 == site // 2] == [
            x for x in two[0] if x // 2 == site // 2
        ]
    assert positions(one[0], 98) == [346, 358, 368]
    assert positions(one[0], 105) == [181, 363, 365]
    assert positions(one[0], 96) == [360, 362, 366]
    assert positions(two[0], 98) == [468, 470, 472]
    assert positions(two[0], 105) == [211, 465, 475]
    visits = reports[98, 105]["visits"]
    assert visits[42] == [[508, 508, 510], [413, 415, 415]]
    assert visits[82] == [[509, 509, 509], [413, 413, 416]]
    return {str(k): visits[k] for k in (42, 82)}


def transfer(bank, paths, report):
    a, b = report["pair"]
    score = Counter()
    for src, (path, _) in enumerate(paths):
        queue = {v: iter(log) for v, log in zip((a, b), report["visits"][src])}
        counts = {v: bank["credit"][v] for v in (a, b)}
        seen = set()
        previous = prev_site = prev_private = None
        for site in path:
            if site not in queue:
                continue
            counts[site] += 1
            other = b if site == a else a
            received = next(queue[site])
            if other in seen:
                assert received == counts[other]
            current = counts[site] + received
            if len(seen) == 2:
                assert current == previous + 1
                score["hits"] += 1
                score["switches"] += site != prev_site
                score["own_misses"] += counts[site] != prev_private + 1
            previous, prev_site, prev_private = current, site, counts[site]
            seen.add(site)
        assert all(next(row, None) is None for row in queue.values())
        score["both"] += len(seen) == 2
    collisions = []
    for src, (left, right) in enumerate(report["doubles"], 1):
        for x, h in enumerate(left, bank["credit"][a] + 1):
            for y, j in enumerate(right, bank["credit"][b] + 1):
                if (
                    x + h == y + j
                    and x > j
                    and y > h
                    and h > bank["credit"][b]
                    and j > bank["credit"][a]
                ):
                    collisions.append((src, (x, h), (y, j)))
    if (a, b) == (0, 7):
        assert (24, (580, 583), (584, 579)) in collisions
    return score, len(collisions)


def predict(bank, visits, paths):
    # The forecast is fixed on 42 and 82. Exclude both from scoring.
    counts = Counter()
    misses = []
    grouped = defaultdict(Counter)
    for record, (stamps, _), (_, events) in zip(
        bank["records"], visits, paths, strict=True
    ):
        src = record["src"]
        if src in (42, 82) or record["words"][98][:6] != "fcf8fd":
            continue
        forecast = 510 if stamps[1] < 509 else 509
        actual = stamps[2] if len(stamps) > 2 else None
        grouped[tuple(stamps[:2])][actual] += 1
        counts["cases"] += 1
        counts["reports"] += actual == forecast
        counts["constant_510"] += actual == 510
        if actual != forecast:
            misses.append(src)
        arrivals = [p for p in events[98] if p[1] == 98]
        counts["tickets"] += len(arrivals) > 2 and arrivals[2][:4] == (103, 98, 0, 159)
    counts["prefix_ceiling"] = sum(max(row.values()) for row in grouped.values())
    return dict(
        counts, misses=misses, groups={str(k): dict(v) for k, v in grouped.items()}
    )


def analyze(bank):
    assert [r["src"] for r in bank["records"]] == list(range(158))
    paths = [follow(bank, r) for r in bank["records"]]
    reports = {tuple(r["pair"]): r for r in bank["readers"]}
    result = {
        "crossing": crossing(bank, paths, reports),
        "pairs": {},
        "forecast": predict(bank, reports[98, 105]["visits"], paths),
    }
    for pair, expected in [
        ((98, 105), (369, 180, 0)),
        ((96, 103), (337, 178, 0)),
        ((0, 7), (631, 457, 6)),
    ]:
        report = reports[pair]
        assert len(report["visits"]) == 158 and len(report["doubles"]) == 157
        score, collisions = transfer(bank, paths, report)
        assert (score["hits"], score["switches"], collisions) == expected
        result["pairs"][str(pair)] = dict(score, incomparable=collisions)
    return result
