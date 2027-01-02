"""Match the two echo paths, six registered traces and 52's issue positions."""

from collections import Counter, defaultdict
from graphlib import TopologicalSorter
from gzip import decompress
from hashlib import sha256
from json import loads
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "radar.py"))
BASE = "7885ae06ac2a8425d122c8ce6bd81c49a923672864c05466979dfcb19c30827e"
SPLIT = "02d0ff23d33176792a786ea5ba50e678226ffeae958a20d6eff753e27c0048a2"
READERS = (52, 33, 79, 35, 110)


def archive(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return loads(raw)


def follow(raw, roster, sink, before=None):
    # Both inputs start from settlement. Directed ticket ordinals restart
    # together on every link, and the carried marks continue from the prefix.
    edges = TopologicalSorter()
    send, take = {}, {}
    for site, book in raw.items():
        u = int(site)
        count = Counter()
        for i, x in enumerate(bytes.fromhex(book)):
            assert x < 6
            v = roster[u][int(x >= 3)][x % 3]
            e = (u, i)
            edges.add(e, *([(u, i - 1)] if i else []))
            if v == sink:
                continue
            count[x] += 1
            a, b = (u, v) if x < 3 else (v, u)
            ledger = send if x < 3 else take
            ticket = (a, b, count[x])
            assert ticket not in ledger
            ledger[ticket] = e
    assert send.keys() == take.keys()
    origin = {take[t]: send[t] for t in send}
    for end, start in origin.items():
        edges.add(end, start)
    states = {} if before is None else before.copy()
    carried = {}
    traces = defaultdict(list)
    for e in edges.static_order():
        u = e[0]
        row = states.get(u, dict.fromkeys(READERS, 0))
        if e in origin:
            other = carried[origin[e]]
            row = {k: max(row[k], other[k]) for k in READERS}
            if u in READERS:
                row[u] += 1
                for k in READERS:
                    if u != k:
                        traces[f"{u}/{k}"].append(row[k])
        states[u] = carried[e] = row
    return states, traces, origin


def ordinal(prefix, roster):
    for a, b, j in (
        (52, 33, 12),
        (33, 52, 17),
        (52, 79, 13),
        (79, 110, 7),
        (110, 79, 4),
        (79, 52, 7),
        (52, 35, 12),
    ):
        assert bytes.fromhex(prefix[str(a)]).count(roster[a][0].index(b)) == j - 1
        assert bytes.fromhex(prefix[str(b)]).count(3 + roster[b][1].index(a)) == j - 1


def trial(label, row, opened, roster, sink, n, k, split):
    raw = row["books"]
    _, reports, edge = follow(raw, roster, sink, opened)
    peers = (33, 79, 35) if split else (33, 79)
    expected = {
        key: reports[key] for peer in peers for key in (f"52/{peer}", f"{peer}/52")
    }
    assert row["marks"] == expected and set(expected) == set(row["marks"])
    w = {int(u): "".join(map(str, bytes.fromhex(s))) for u, s in raw.items()}
    assert (
        w[52].startswith("142") and w[33].startswith("40") and w[110].startswith("32")
    )
    assert edge[52, 1] == (35, 5) and edge[33, 0] == (52, 2)
    v = w[52].index("0")
    far = n >= 3
    assert w[79].startswith("31352" if far else "3152")
    assert edge[79, 0] == (52, v) and edge[110, 0] == (79, 1)
    assert edge[79, 2 + int(far)] == (110, 1)
    if far:
        assert edge[79, 2] == (52, w[52].index("0", v + 1))
    a, b, c = [i for i, x in enumerate(w[52]) if x >= "3"][:3]
    assert a == 1 and edge[52, b] == (33, 1) and edge[52, c] == (79, 3 + int(far))
    assert [w[52][i] for i in (a, b, c)] == list("435")
    assert reports["52/33"][:3] == [50 if label == R["B"] else 49, 51, 51]
    assert reports["52/79"][:3] == [19, 19, 21 + int(far)]
    assert reports["33/52"][0] == 35
    first = 35 if k else 36
    assert reports["79/52"][: 2 + int(far)] == (
        [first, 36, 36] if far else [first, first]
    )
    issues = [i for i, x in enumerate(w[52]) if x < "3"][1:]
    assert v == issues[1]
    assert b - a - 1 == 1 + min(2, k)
    if split:
        assert reports["52/35"][:3] == [39] * 3
        assert reports["35/52"][3] == 35 + (k < 2)
        assert edge[35, 6] == (52, issues[2])
        assert "".join(w[52][i] for i in issues[:8]) == "20120120"
        j = (5, 3, 4)[min(k, 2)]
        assert issues[j + 1] < c < issues[j + 2]
        assert (issues[2] < b) == (k >= 2)
        assert (issues[5] < c) == (k != 1)
        assert (issues[6] < c) == (k == 0)
        # The issues on the two sides of the crossings are from the same book.
        assert (issues[1] < b) == (k > 0)
    if n in (1, 2):
        assert issues[n + 1] < c < issues[n + 2]
        assert (v < b) == (k > 0)
        if k == 2:
            assert issues[2] < b < issues[3]
    return w[52], reports


def check():
    base = archive("books.json.gz", BASE)
    split = archive("split.json.gz", SPLIT)
    assert set(base) == set(split) == {R["A"], R["B"], R["CONTROL"]}
    assert base[R["A"]] == base[R["CONTROL"]] and split[R["A"]] == split[R["CONTROL"]]
    single = {70: [*range(9), 12, 24], 71: [*range(1, 9), 12]}
    for label, prefix, roster, sink, cases, _ in R["load"]():
        ordinal(prefix, roster)
        opened, _, _ = follow(prefix, roster, sink)
        assert [opened[i][i] for i in (52, 33, 79, 35, 110) if i in READERS] == [
            34,
            50,
            19,
            36,
            11,
        ]
        assert base[label]["70/0"]["books"] == cases[52]["books"]
        assert set(base[label]) == {f"{s}/{n}" for s in single for n in single[s]}
        assert set(split[label]) == {
            f"{n}/{k}" for n in (8, 11, 19) for k in (0, 1, 2, 3, n)
        }
        for table, is_split in ((base, False), (split, True)):
            for key, row in table[label].items():
                i, j = map(int, key.split("/"))
                n, k = (i, j) if is_split else (j, j if i == 70 else 0)
                w, marks = trial(label, row, opened, roster, sink, n, k, is_split)
                if is_split:
                    if k >= 2:
                        assert row == table[label][f"{n}/2"]
                    if n == 8 and k in (0, n):
                        earlier = base[label][f"{71 if k == 0 else 70}/8"]
                        assert row["books"] == earlier["books"]
                        assert all(
                            marks[v] == values for v, values in earlier["marks"].items()
                        )
                elif n >= 7:
                    assert w.startswith("142013201520" if i == 70 else "142301201250")
        print(
            label,
            "20 single top-ups and 15 splits. Both echoes, full marks and order verified.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
