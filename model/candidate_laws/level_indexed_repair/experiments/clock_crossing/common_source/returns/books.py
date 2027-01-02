"""Read the original signed payments and isolate the quiet openings from the probes."""

from collections import Counter
from hashlib import sha256
from itertools import groupby
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE.parent / "verify.py"))
A, C = READER["A"], READER["C"]
SHA = {
    "nested": "8d809550eb8d52feb7c0c35718ba969d27164fa1e5a60889e57f31253fbdde9c",
    "priority": "acf6170b7239baf71a9be400b4ec55a1927a31c58cb2ef565205e5ad3ea0237a",
    "marks": "a13f27b3a9c875a9a82bdadb01cbf59791aff3bd20e853460e84e83aef9da5d7",
    "returns": "99edf117f91282ccb838614b9566f5f57a6b0c6266450458522bb9d69e146f8e",
    "cycle": "ddf33f5c7e0d38b8428130e1c9152b3f75f81ed3913e257034f319478c883df3",
}
CYCLE = (2, 7, 8, 25, 32, 21, 22, 13)


def read(name):
    raw = lzma.decompress((HERE / f"{name}.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == SHA[name]
    return json.loads(raw)


def load():
    cases = read("returns")
    assert len(cases) == 12
    for i, d in enumerate(cases):
        j = i//2
        n = 38 if j < 4 else 158
        assert d["law"] == "level_indexed_repair/0.1"
        assert d["options"] == dict(level=int(j >= 4), placement=1, stock=1,
                                    seed=63445+j, reverse_priority=bool(i % 2))
        assert d["extra"] == (3, 3, 1, 2, 3, 1)[j]
        assert d["sites"] == list(range(n)) and d["sink"] == n+2
        assert len(set(map(tuple, d["names"]))) == len(d["tape"]) == n
        assert d["names"] == cases[8 if j >= 4 else 0]["names"]
    return cases


def split(station, tape, roster, intake, initial):
    """Use only the station's receipt/issue sequence. The key is its last credit."""
    counts = Counter()
    groups = []
    got = {}
    sent = {}
    credit = 0
    ready = initial
    for incoming, run in groupby(tape, key=lambda x: x % 8 >= 3):
        entries = list(run)
        if incoming:
            assert ready == 0
            ready = len(entries)
            slots = [x % 8-3 for x in entries]
            assert slots == sorted(set(slots)) and max(slots) < 3
            credit += ready
            groups.append((credit, tuple(intake[z] for z in slots)))
        else:
            assert len(entries) == ready <= 3
            ready = 0
        for x in entries:
            if incoming:
                u = intake[x % 8-3]
                assert u >= 0
                counts[u, 1] += 1
                got[u, station, counts[u, 1]] = credit, x//8
            else:
                v = roster[x % 8]
                counts[v, 0] += 1
                sent[station, v, counts[v, 0]] = credit, x//8
    assert ready == 0
    return groups, got, sent


def records(d, custom=()):
    books = []
    for u, w in enumerate(A["tape"](d)):
        row = d["graph"][u]
        expected = sorted(i for i in row if i != d["sink"])
        if d["options"]["reverse_priority"]:
            expected.reverse()
        if u in custom:
            assert sorted(d["intake"][u]) == sorted(row)
        else:
            assert d["intake"][u] == expected+[-1]*(3-len(expected))
        issues = [x % 8 for x in w if x % 8 < 3]
        assert all((x+1) % 3 == y for x, y in zip(issues, issues[1:]))
        books.append(split(u, w, row, d["intake"][u], d["extra"] if u % 2 == 0 else 0))
    return books


def work(d, trials, donors):
    previous = A["tape"](d)
    for t, u in zip(trials, donors, strict=True):
        assert (t["source"], t["count"]) == (u, 6480)
        words = A["tape"](t)
        A["match"](d, words, previous, u, 6480)
        previous = words


def arm_prices(d):
    work(d, d["trials"], (21, 32, 22))
    probes = {t["source"]: A["local"](d, t, 21) for t in d["trials"]}
    row = d["graph"][21]
    assert row == [6, 32, 22]
    j = C["calibrate"](21, 6, row, probes)
    return [6480*(j[21, 21]+j[u, u]-2*j[21, u]) for u in row]


def cycle_prices(d, trials, cycle):
    work(d, trials, cycle)
    turns = {}
    for u in cycle:
        for t in trials:
            sent, _ = C["totals"](bytes.fromhex(t["tape"][u]).translate(A["CODE"]))
            assert len(set(sent)) == 1
            turns[u, t["source"]] = sent[0]
    costs = []
    for u, v in zip(cycle, cycle[1:]+cycle[:1], strict=True):
        assert v in d["graph"][u] and turns[u, v] == turns[v, u]
        costs.append(turns[u, u]+turns[v, v]-turns[u, v]-turns[v, u])
    return costs


def check_costs(cases):
    arms = arm_prices(cases[0])
    prices = cycle_prices(cases[2], read("cycle"), CYCLE)
    assert arms == [4202, 4052, 4122]
    assert prices == [4212, 4202, 4202, 4052, 4052, 4122, 4202, 4212]
    diff = Counter(prices[::2])
    diff.subtract(prices[1::2])
    assert +diff == {4202: 1} and -diff == {4122: 1}
    print("work per 6480", list(map(int, arms)), prices)
