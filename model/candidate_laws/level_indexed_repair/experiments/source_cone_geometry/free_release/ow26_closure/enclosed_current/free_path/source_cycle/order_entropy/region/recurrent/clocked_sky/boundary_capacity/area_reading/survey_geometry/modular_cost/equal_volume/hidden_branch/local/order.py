"""Use only observer 0's response order to predict the independent pair table."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE.parent / "ends.py"))
R = E["R"]
PLAN = "e2ed36ba7fe8eda295b68b4d1552183cb5d00bf8b5d4e584936b49e616c8c100"
DIGEST = "3a0bb2280b2c7716e714e1710f0b45931e7009e4c0a08e5965208dd6f20628f7"


def lag(bits):
    assert len(bits) == 47 and bits.count("1") == 21
    return sum(a == b == "1" for a, b in zip(bits, bits[18:] + bits[:18], strict=True))


def dictionary(near):
    # Work only inside the branch rooted at 7. Absorb at 0 or 640.
    sites = [7]
    for i in sites:
        sites.extend(j for j in near[i] if j not in sites and j not in (0, 640))
    words = Counter()
    for state in product(range(3), repeat=len(sites)):
        last = dict(zip(sites, state, strict=True))
        out = {i: near[i][last[i]] for i in sites}
        if any(out.get(v) == i for i, v in out.items()):
            continue
        w = ""
        for _ in range(47):
            v = 7
            while v in last:
                last[v] = (last[v] + 1) % 3
                v = near[v][last[v]]
            w += str(int(v == 0))
        assert tuple(last.values()) == state
        words[w] += 1
    return words


def alternatives(layout):
    words = {key: dictionary(near) for key, near in layout.items()}
    for k, counts in words.items():
        lags = Counter()
        for w, n in counts.items():
            lags[lag(w)] += n
        assert lags == {"A": {11: 141}, "B": {19: 940, 20: 47}}[k]
    a, b = words["A"], words["B"]
    assert (len(a), len(b)) == (94, 517)
    assert not {w[:37] for w in a} & {w[:37] for w in b}
    common = {w[:36] for w in a} & {w[:36] for w in b}
    assert common == {"010101010010101001100101010010101010"}
    w = next(iter(common))
    assert any(v.startswith(w + "0") for v in a) and any(
        v.startswith(w + "1") for v in b
    )
    return words


def predict(tape, door, inlet, words):
    # Only observer 0's signed entries and local labels are available here.
    after = [b for a, b in zip(tape, tape[1:]) if a == door + 8][:47]
    assert all(8 <= b <= 10 or b == inlet + 11 for b in after)
    w = "".join(str(int(b == inlet + 11)) for b in after)
    score = lag(w)
    key = {11: "A", 19: "B", 20: "B"}[score]
    assert w in words[key]
    assert [k for k, lst in words.items() if any(v[:37] == w[:37] for v in lst)] == [
        key
    ]
    return key, score


def follow(near, intake, start, test):
    # Audit the one-unit preparation with all tickets, separately from prediction.
    positions, raw = test
    assert len(positions) == 144
    tapes = {u: bytes.fromhex(w) for u, w in zip(near, raw, strict=True)}
    at = Counter()
    last = dict(zip(near, start, strict=True))
    for cut in positions:
        assert at[0] == cut
        u = 0
        while u != 640:
            last[u] = (last[u] + 1) % 3
            assert tapes[u][at[u]] == 8 + last[u]
            at[u] += 1
            v = near[u][last[u]]
            if v != 640:
                assert tapes[v][at[v]] == 11 + intake[v].index(u)
                at[v] += 1
            u = v
    assert all(at[u] == len(t) for u, t in tapes.items())


def load(path, digest):
    data = decompress(path.read_bytes())
    assert sha256(data).hexdigest() == digest
    return json.loads(data)


def check():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    E["check"]()
    prior = load(HERE.parent / "books.json.gz", R["DIGEST"])
    layout = {
        row[2]: dict(zip(R["BASE"] + R["EXTRA"][row[2]], row[3], strict=True))
        for row, _, _ in prior
    }
    words = alternatives(layout)
    _, column = R["geometry"]({0: 5640, 7: 2520, 33: 2115, 65: 2209})
    samples = load(HERE / "probe.json.gz", DIGEST)
    cases = product(((1477, False), (1901, False), (1901, True)), R["EXTRA"])
    for ((seed, rev), key), (row, test, trial) in zip(cases, samples, strict=True):
        assert row[:3] == [seed, rev, key]
        sites = R["BASE"] + R["EXTRA"][key]
        near, intake, opening = (dict(zip(sites, v, strict=True)) for v in row[3:6])
        assert near == layout[key]
        assert all(
            sorted(i for i in near[u] if i != 640)
            == sorted(i for i in intake[u] if i != -1)
            for u in sites
        )
        paid = R["M"]["purchase"](
            sites, dict.fromkeys(sites, ()), row, 7, 10800, row[6]
        )
        assert all(paid.values())
        start = tuple((opening[u] + paid[u] - 1) % 3 for u in sites)
        out = {u: near[u][i] for u, i in zip(sites, start, strict=True)}
        assert all(out.get(v) != u for u, v in out.items())
        follow(near, intake, start, test)
        result, score = predict(
            bytes.fromhex(test[1][1]), near[0].index(7), intake[0].index(7), words
        )
        # The arbitrary shape chosen on the far branch gives the same forecast.
        forecast = E["table"](E["SPLITS"][result], E["SPLITS"]["A"])
        if seed == 1477:
            assert trial is None
            old, _, trial = prior[list(R["EXTRA"]).index(key)]
            assert old == row
        table, replies = R["serial"](near, intake, start, trial, column)
        assert table == forecast and result == key
        assert replies == {"A": (1876, 2412), "B": (2144, 2144)}[result]
        print(seed, rev, "lag count", score, "predicts", result, "verified", replies)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
