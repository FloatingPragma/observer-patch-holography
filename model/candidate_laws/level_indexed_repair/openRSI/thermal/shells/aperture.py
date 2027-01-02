"""Compare regional records on every single outside grant. See APERTURE.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_aperture.py"))
DIGEST = "59067afa91f9ad6168c730d74e6673c1482746252e608605f32a3a351b5bca60"


def regions(links):
    g = run_path(str(HERE / "contact_chart.py"))
    chart, _ = g["chart"](links, 1338, 22)
    groups = []
    for w in (1338, 1116, 1580):

        def r(u):
            return g["norm"](g["add"](chart[u], chart[w], -1))

        group = {u for u in chart if r(u) <= 169}
        assert len(group) == 406
        assert all(set(links[u]) <= chart.keys() for u in group)
        groups.append(group)
    outside = set(links) - set.union(*groups)
    assert {0, 5} <= outside and len(outside) == 5950
    return groups, outside


def start(links, hand, loads, trials, name, after):
    # Every load opens empty and gets no grant until top-up.
    words = A["words"](trials, name, after)
    empty = set() if after else {u for u in loads if len(words.get(u, ())) % 2 == 0}
    doors = hand.copy()
    for u, w in words.items():
        for code in w:
            if code % 8 < 3:
                assert code % 8 == doors[u]
                doors[u] = (doors[u] + 1) % 3
    return doors, empty


def path(links, doors, empty, h):
    # A single isolated increment, including the terminal recipient.
    paid = {}
    p = [h]
    while h in links and h not in empty:
        k = paid.get(h, doors[h])
        paid[h] = (k + 1) % 3
        h = links[h][k]
        p.append(h)
    return p


def read(links, rev, p, record):
    # Even the incoming reports that the receiver would discard are included.
    h, rows, packets = record
    assert p[0] == h and len(p) == len(packets) + 1
    streams = {u: iter(bytes.fromhex(w)) for u, w in rows}
    assert len(streams) == len(rows)
    words = {}
    for u, v, msg in zip(p[:-1], p[1:], packets, strict=True):
        assert len(msg) == 13
        code = next(streams[u])
        assert code == 8 * msg[0] + links[u].index(v)
        words.setdefault(u, []).append((code, tuple(msg)))
        if v in links:
            slot = sorted((w for w in links[v] if w in links), reverse=rev).index(u)
            incoming = next(streams[v])
            assert incoming == 8 * msg[0] + 3 + slot
            words.setdefault(v, []).append((incoming, tuple(msg)))
    assert all(next(s, None) is None for s in streams.values())
    return words


def classes(items):
    # The first representative indexes each equivalence class.
    seen = {}
    return tuple(seen.setdefault(x, i) for i, x in enumerate(items))


def survey(records, groups, links):
    # One additional alternative represents every silent launch and the blank.
    records = records + [{}]

    def report(b, g, full):
        return tuple(
            (u, tuple(w) if full else tuple(c % 8 for c, _ in w))
            for u, w in sorted(b.items())
            if u in g
        )

    result = []
    for g in groups:
        rim = {u for u in g if not set(links[u]) <= g}
        assert len(rim) == 51
        full = classes(report(b, g, True) for b in records)
        assert full == classes(report(b, rim, False) for b in records)
        result.append(full)
    assert [len(set(r)) for r in result] == [12, 16, 11]
    return result, {
        u: classes(tuple(b.get(u, ())) for b in records) for u in set.union(*groups)
    }


def bits(p, groups):
    touched = set(p)
    return tuple(int(bool(g & touched)) for g in groups)


def check():
    raw = decompress((HERE / "aperture.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    _, links, hand, inner, loads, _, stored = A["load"]()
    groups, outside = regions(links)
    assert inner <= set.intersection(*groups)
    paths = {}
    tables = {}
    for (rev, trials), (flag, arms) in zip(stored, json.loads(raw), strict=True):
        assert rev == flag
        jobs = [(n, a) for n in A["NAMES"] for a in (False, True)]
        for (name, after), (key, at, rows) in zip(jobs, arms, strict=True):
            assert (key, at) == (name, after)
            d, e = start(links, hand, loads, trials, name, after)
            if rev:
                assert tables[key, at] == (d, e)
            else:
                tables[key, at] = d, e
                hits = {}
                for h in sorted(outside):
                    p = path(links, d, e, h)
                    if (
                        not outside.issuperset(p[:-1])
                        or p[-1] in links
                        and p[-1] not in outside
                    ):
                        hits[h] = bits(p, groups)
                paths[key, at] = hits
            selected = A["AFTER"] if at else A["HITS"]
            assert [r[0] for r in rows] == list(selected)
            records = [read(links, rev, path(links, d, e, r[0]), r) for r in rows]
            if not at:
                assert tuple(paths[key, False]) == A["HITS"]
                partitions, local = survey(records, groups, links)
                if name == "north":
                    reference, individual = partitions, local
                else:
                    assert partitions == reference
                    changed = {u for u in local if local[u] != individual[u]}
                    assert len(changed) == (106 if name == "low" else 67)
        print(
            "Reversed intake",
            rev,
            "full and rim partitions",
            [len(set(y)) for y in reference],
        )

    assert paths["north", False] == paths["low", False] == paths["inside", False]

    # For a fresh fair choice of pulse or silence at each public setting,
    # twice the central-minus-displaced entropy in bits is the hit contrast.
    def contrast(t):
        a, b, c = t
        return 2 * a - b - c

    def differences(h):
        x, y, z = [contrast(paths[k, True].get(h, (0, 0, 0))) for k in A["NAMES"]]
        return x - y, x - z

    totals = Counter(differences(h) for h in outside)
    print("After top-up", totals)
    assert differences(3104) == (-1, -1)
    assert paths["north", True][3104] == (1, 1, 1)
    assert paths["low", True][3104] == paths["inside", True][3104] == (1, 0, 1)
    assert totals == {(0, 0): 5921, (1, 1): 1, (-1, -1): 17, (0, 1): 11}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
