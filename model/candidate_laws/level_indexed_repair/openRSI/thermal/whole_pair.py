"""Two actual dispatches on whole opening 5007, compared across single releases."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[2] / "openwave"
FULL = ROOT / "anchor_test/full_opening"
ARRIVAL = ROOT / "charge/coverage/signed_exits/arrival"
SITES = range(38)
PAIR = (17, 15)


def load(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def trace(source, data, opening, challenges, read_probe):
    """Follow the only outstanding unit, pairing tickets and checking the packet."""
    doors, slots, hand, initial = opening
    raw, journals, packets = data["flights"][source]
    words = [bytes.fromhex(raw[str(u)]) for u in SITES]
    positions = [0] * 38
    credits, next_door = initial.copy(), hand.copy()
    known = [tuple(r) for r in data["known"]]
    pages = [tuple(r) for r in data["pages"]]
    reports = {u: [] for u in PAIR}
    tests = {}
    # The challenge reader uses screen index 40 for collection.
    roster = {
        u: (
            [40 if x == 38 else x for x in doors[u]],
            slots[u] + [-1] * (3 - len(slots[u])),
        )
        for u in SITES
    }

    def entry(u, kind, peer, code, packet):
        j = positions[u]
        row = journals[u][j]
        assert row["kind"] == kind and row["clock"]["credit"] == credits[u]
        assert row["previous"] == len(data["opening"][u]) - 1 + j
        assert row["peer"] == (None if peer == 38 else [str(peer // 2), peer % 2])
        assert row.get("grantsSincePrevious", []) == (
            [1] if u == source and not j else []
        )
        assert words[u][j] == 248 + code and row["packetLabels"] == 31
        if u in PAIR:
            reports[u].append((row, packet))
        positions[u] += 1
        return row

    path = [source]
    for k, (u, *fields) in enumerate(packets):
        assert u == path[-1] and tuple(fields) == known[u] + pages[u]
        d = next_door[u]
        v = doors[u][d]
        next_door[u] = (d + 1) % 3
        issue = entry(u, "debit", v, d, fields)
        path.append(v)
        if v == 38:
            continue
        credits[v] += 1
        receipt = entry(v, "credit", u, 3 + slots[v].index(u), fields)
        assert issue["contact"] == receipt["contact"]
        known[v] = tuple(
            credits[v] if v == reader else max(known[v][i], known[u][i])
            for i, reader in enumerate((0, 11))
        )
        pages[v] = tuple(a or b for a, b in zip(pages[v], pages[u], strict=True))
        if v in (0, 11):
            assert receipt["latestForeignCredit"] == known[v][int(v == 0)]
        if v in PAIR and source in (2, 20):
            # Separate copies only. No change to the original trajectory.
            station, credit, a, b = challenges[source][k]
            assert (station, credit) == (v, credits[v]) and a == b
            _, log, _ = read_probe(
                a, dict(enumerate(next_door)), v, credit, receipt["version"], roster
            )
            tests[v, credit] = log, a[0]
    assert path[-1] == 38 and len(path) == len(challenges[source]) + 2
    assert positions == list(map(len, journals)) == list(map(len, words))
    return path, reports, tests


def check():
    opening = run_path(str(FULL / "read.py"))["opening"]()
    doors, _, _, credits = opening
    assert (credits[17], credits[15], credits[10]) == (92, 90, 96)
    assert all(u not in doors[v] for u in (2, 20) for v in PAIR)
    data = load(
        ARRIVAL / "books.json.gz",
        "d14ce3cd9a68d3da2425e91a6dd45c87230da0f22381c03e7f4d51b7ce8af0dc",
    )
    assert data["mask"] == [31] * 38
    challenges = load(
        ARRIVAL / "active.json.gz",
        "c626f0b735cefb0155d6f02adee9091649e46e255688a42552daaf96e760cb83",
    )
    ordinary, _ = load(
        FULL / "books.json.gz",
        "ccbe58a9be84d475c5973b82036fd3a2c79b627da81d2fae1655237f0a2e743b",
    )
    read_probe = run_path(str(ARRIVAL / "probe_read.py"))["read_probe"]
    runs = {}
    for source in (1, 2, 20):
        first, _probe = next(
            records for grants, records in ordinary if grants == [source]
        )
        raw = data["flights"][source][0]
        assert first[1] == {h: w for h, w in raw.items() if w}
        runs[source] = trace(source, data, opening, challenges, read_probe)
    p, left, tests = runs[2]
    q, right, controls = runs[20]
    assert left == right
    for u, word in zip(PAIR, ("fbf9fdfa", "fcfafbf8"), strict=True):
        assert data["flights"][2][0][str(u)] == word
        assert all(fields[:2] == [101, 99] for _, fields in left[u])
    assert tests.keys() == controls.keys() == {(17, 93), (17, 94), (15, 91), (15, 92)}
    for key, (log, full) in tests.items():
        assert log == controls[key][0] and full != controls[key][1]
        assert len(log) == (10 if key[1] % 2 else 8)
    assert runs[1][1][15][0][0]["peer"] == ["5", 0]  # 10, instead of 12

    def at(path, u):
        return [i for i, v in enumerate(path) if u == v]

    assert (at(p, 17), at(p, 15)) == ([17, 19], [43, 45])
    assert (at(q, 15), at(q, 17)) == ([19, 25], [39, 41])
    assert p[17:20] == q[39:42] == [17, 26, 17]
    assert p[43:46] == [15, 10, 15]
    assert q[19:26] == [15, 10, 19, 10, 1, 10, 15]
    assert (p[p.index(10) - 1], q[q.index(10) - 1]) == (1, 15)
    flights = [
        at(path, b)[0] - at(path, a)[0] for path, a, b in ((p, 17, 15), (q, 15, 17))
    ]
    assert flights == [26, 20]
    print("Matched issues, minimum directed flights", flights, "total", sum(flights))
    print("Four active local replies match across the two preparations.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
