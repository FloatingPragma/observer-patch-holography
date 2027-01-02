"""Check the exterior work comparison and the two-grant bound. See THIRD_GRANT.md."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "aperture.py"))
LAB = run_path(str(HERE / "acquire_third_grant.py"))
DIGEST = "bee6d9214439f8747f9f50a1185c5c5b66fca1e7645343ae52a37de27825958f"
SOURCE = (1350, 1852)
METERS = (1354, 720)
TAIL = [1852, 1719, 1588, 1465, 1346, 1467, 1346, 1233, 1126, 1237, 1350]


def barrier(links, doors, empty, groups, outer):
    common = set.intersection(*groups)
    assert common & empty == set(SOURCE)
    core = set(TAIL)
    assert core <= common
    path = A["path"]
    assert path(links, doors, empty - {1852}, 1852) == TAIL
    for h in core - {1852, 1467}:
        p = path(links, doors, empty, h)
        assert set(p) <= core and p[-1] == 1350
    assert set(links[1467]) == {1590, 1350, 1346}
    assert set(links[1590]) == {1721, 1467, 1719}
    for h, targets in ((1590, [1721]), (1721, [1854, 1594, 1590])):
        assert [links[h][(doors[h] + j) % 3] for j in range(len(targets))] == targets
    assert {1854, 1594} <= empty
    assert len(outer) == 5950
    for h in outer:
        p = path(links, doors, empty, h)
        assert 1590 not in p and 1721 not in p
        if h != 3647:
            assert not core.intersection(p)
        else:
            assert len(p) == 86 and p[-1] == 1350
            second = doors.copy()
            for u in p[:-1]:
                second[u] = (second[u] + 1) % 3
            assert path(links, second, empty - {1350}, 3647) == [3647, 3838]


def block(links, rev, doors, empty, grants, rows):
    # Check issued words, intake slots and labels against one another.
    # Compute the issue totals independently by clearing the units in series.
    serial = Counter()
    for h in grants:
        p = A["path"](links, doors, empty, h)
        empty.remove(p[-1])
        for u in p[:-1]:
            serial[u] += 1
            doors[u] = (doors[u] + 1) % 3
    issued = Counter()
    outgoing, incoming = defaultdict(list), defaultdict(list)
    jobs = {}
    assert len(dict(rows)) == len(rows)
    for u, w in rows:
        slots = sorted((v for v in links[u] if v in links), reverse=rev)
        for j, code in enumerate(bytes.fromhex(w)):
            mark, k = divmod(code, 8)
            if k < 3:
                assert k == (doors[u] - serial[u] + issued[u]) % 3
                issued[u] += 1
                v = links[u][k]
                outgoing[u, v].append(mark)
                if j == 0 and u in grants:
                    jobs[u] = v
            else:
                assert k < 6
                incoming[slots[k - 3], u].append(mark)
    assert issued == serial and outgoing == incoming
    return Counter({edge: len(v) for edge, v in incoming.items()}), jobs


def check():
    raw = decompress((HERE / "outside_work.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    _, links, hand, _, loads, _, stored = LAB["A"]["load"]()
    groups, outer = A["regions"](links)
    chart = run_path(str(HERE / "contact_chart.py"))
    xy, _ = chart["chart"](links, 1338, 22)
    weights = {
        u: [
            169 - chart["norm"](chart["add"](xy[u], xy[c], -1))
            for c in (1338, 1116, 1580)
        ]
        for u in SOURCE
    }
    assert weights == {1350: [22, 25, 13], 1852: [22, 13, 25]}
    for (rev, trials), (flag, rows) in zip(stored, json.loads(raw), strict=True):
        assert rev == flag
        doors, empty = A["start"](links, hand, loads, trials, "low", False)
        assert set(METERS) <= (outer & empty & loads)
        barrier(links, doors, empty, groups, outer)
        tests = [(h, b) for h in LAB["ARMS"] for b in LAB["PROGRAMS"]]
        for (h, batches), (observed, records) in zip(tests, rows, strict=True):
            assert tuple(observed) == h
            d, v = doors.copy(), empty.copy()
            if h:
                assert records[0] == []
                block(links, rev, d, v, h, records[0])
                records = records[1:]
            # Fresh-copy top-up at each source and the double-3647 control.
            count = sum(map(len, batches))
            if count < 3:
                assert len(records) == 1
                moves, jobs = block(links, rev, d, v, batches[0], records[0])
                if count == 1:
                    u = batches[0][0]
                    wanted = {1852: 1719, 1350: 1471}
                    assert jobs == ({u: wanted[u]} if u in h else {})
                else:
                    assert moves[3647, 3838] == 1 and not any(
                        u == 1852 for u, _ in moves
                    )
                continue
            # Infer both inputs solely from the two exterior terminals.
            data, trigger = records[:-1], records[-1]
            received = Counter()
            for batch, words in zip(batches, data, strict=True):
                moves, _ = block(links, rev, d, v, batch, words)
                received.update(
                    {
                        (u, w): n
                        for (u, w), n in moves.items()
                        if w in outer and w != 1854
                    }
                )
            assert not set(SOURCE).intersection(v)
            y = received[1471, 1354]
            z = received[809, 720]
            assert y in (0, 1) and z in (0, 1)
            assert received == Counter({(1471, 1354): y, (734, 809): z, (809, 720): z})
            estimated = tuple(u for u, n in zip(SOURCE, (y, z), strict=True) if n)
            assert estimated == h
            _, worked = block(links, rev, d, v, METERS, trigger)
            assert worked == {
                u: v
                for u, v in ((1354, 1475), (720, 807))
                if (u == 1354 and y) or (u == 720 and z)
            }
            # The displaced quadratic weights of the compact change.
            measured = [22 * (y + z), 25 * y + 13 * z, 13 * y + 25 * z]
            assert measured == [sum(weights[u][i] for u in h) for i in range(3)]
            assert 2 * measured[0] - measured[1] - measured[2] == 6 * len(h)
            assert measured[1] - measured[2] == 12 * (y - z)
        print("Verified", len(rows), "work trials, reversed intake", rev)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
