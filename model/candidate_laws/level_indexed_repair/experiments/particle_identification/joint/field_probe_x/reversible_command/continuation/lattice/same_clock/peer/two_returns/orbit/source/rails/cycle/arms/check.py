"""Regenerate payments and credit marks, then predict counts from the buyers' books."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
HASH = {
    "one_unit": "c04a8b45afb14a4a25680c6fb5a8df22cb46c26021fe3578a479679efea0782c",
    "local": "be56224c064db995767b8809f94dc21755dcf814dfcdb8b42f85e1e7b554bb3b",
    "arms2": "4e49b68a4efaa858eb14efd111b9de7509a24fae4a04c10585f83027c0f9208c",
    "arms202": "e522873ce6c5163f22db7bd43ec61c5fa647d217ebd4f1520b2277e63d1c4ba9",
    "poles": "3b1e43b7cacbeb2870666efa01921221b19785657bfab493765ecce64b04f906",
    "probe": "540feacb2eea30f9deed7c7325b2543d97fc6e6fe32d1213e604106c35c1d288",
}
DELTA = {"0": 0, "1": 1, "-": -1}
DIRECT = ("X+", "Y-", "X-", "Y+")
SIGNATURE = {(1, 1): 0, (1, 3): 1, (3, 3): 2, (3, 1): 3}
X = ("0001", "0010", "1101", "1110")
Z = {"+": ("0000", "1111", "0101", "1010"), "-": ("0011", "1100", "0110", "1001")}


def load(name):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == HASH[name]
    return json.loads(raw)


def replay(lab, row, word, period):
    ids = lab["ids"] + [lab["sink"]]
    assert len(set(ids)) == 11
    send = [[ids.index(u) for u in line] for line in lab["near"]]
    take = [[ids.index(u) for u in line if u >= 0] for line in lab["priority"]]
    hand = lab["hand"][:]
    stock = row.get("stock", lab["stock"])[:] + [0]
    assert stock[:2] == [1025, 1025]
    for u in range(10):
        assert ids[u] % 2 == lab["names"][u][1]
        assert sorted(take[u]) == sorted(v for v in send[u] if v < 10)
        assert all(u in take[v] and ids[v] % 2 != ids[u] % 2 for v in take[u])
        if u < 2:
            assert send[u][hand[u]] == 1 - u and sorted(take[u]) == sorted(
                [1 - u, 2 + 4 * u, 4 + 4 * u]
            )
        elif u % 2 == 0:
            assert send[u][hand[u]] == int(u >= 6)
            assert send[u][(hand[u] + lab["side"]) % 3] == u + 1
        else:
            assert send[u][hand[u]] == u - 1 and take[u] == [u - 1]
    if "pulses" in row:
        schedule = {
            period * j: tuple(int(u == v) for u in range(2, 10))
            for j, v in enumerate(row["pulses"], 1)
        }
    elif "actions" in row:
        schedule = {
            96 * i + offset: tuple(row["actions"][2 * i + j])
            for i in range(4)
            for j, offset in enumerate((64, 96))
        }
    else:
        schedule = {}
        for i, s in enumerate(word, 1):
            z = DELTA[s]
            schedule[period * i] = (0, 0, 0, 0, 2 + z, 2 - z, 2 - z, 2 + z)
    target = sum(stock) - 10 + sum(sum(q) for q in schedule.values())
    tape = [bytearray() for _ in range(10)]
    latest = [[0, 0] for _ in range(10)]
    front = [[], []]
    stamp = 0
    # The half-service counter is used only for reconstructing the raw archive.
    # Fire from H's own incoming count and completed turn, not an observation time.
    calls = 0
    count = 0
    while stock[10] < target:
        lane = stamp % 2
        active = [i for i in range(10) if ids[i] % 2 == lane]
        paid = set()
        for u in active:
            for _ in range(min(3, stock[u] - 1)):
                d = hand[u]
                tape[u].append(d)
                hand[u] = (d + 1) % 3
                v = send[u][d]
                paid.add((u, v))
                stock[u] -= 1
                stock[v] += 1
        for u in range(10):
            if ids[u] % 2 == lane:
                continue
            for r, h in enumerate(take[u]):
                if (h, u) not in paid:
                    continue
                tape[u].append(3 + r)
                count += int(h == 0 and u == 1)
                for i in range(2):
                    latest[u][i] = max(latest[u][i], latest[h][i])
                if u in (0, 1):
                    latest[u][u] += 1
                    front[u].append(latest[u][1 - u])
        if count in schedule and (1, 0) in paid:
            for u, n in enumerate(schedule[count], 2):
                stock[u] += n
            calls += 1
        stamp += 1
        assert stamp < 5000
    assert calls == len(schedule) and stock == [1] * 10 + [target]
    assert front == row["front"] and [w.hex() for w in tape] == row["words"]


def buyer(lab, row, u, length=320):
    """After each numbered payment to the other buyer, read the returned group."""
    book = bytes.fromhex(row["words"][u])
    ids = lab["ids"]
    peer = ids[1 - u]
    first = lab["near"][u].index(peer)
    slot = 3 + lab["priority"][u].index(peer)
    r = 0
    marks = [None]
    groups = []
    for v in book:
        if v < 3:
            if v == first:
                groups.append([])
            continue
        if v == slot:
            marks.append(row["front"][u][r])
        r += 1
        if groups:
            groups[-1].append(ids.index(lab["priority"][u][v - 3]))
    assert r == len(row["front"][u])
    assert all(g.count(1 - u) == 1 for g in groups[:length]) and len(groups) >= length
    return marks, tuple(
        tuple(g.count(h) for g in groups[:length]) for h in (2 + 4 * u, 4 + 4 * u)
    )


def rotate(t, k):
    k %= 4
    return t[k:] + t[:k]


def sign(bits, j):
    v = sum(bits[j : j + 4])
    assert v in (1, 2)
    return str(v - 1)


def readout(streams, start, stride=5):
    a, b, c, d = streams
    return tuple(
        "".join(sign(s, j) for s in (a, c, b, d))
        for j in range(start + 15, start + 15 + 8 * stride, stride)
    )


def forecast(lab, row, word, period=64, base=None):
    replay(lab, row, word, period)
    r, (a, b) = buyer(lab, row, 0)
    _, (c, d) = buyer(lab, row, 1)
    streams = a, b, c, d
    pulse = "10100100" if lab["side"] == 1 else "10010100"
    stock = row.get("stock", lab["stock"])
    phases = [(stock[u] - 1 + 3 * (stock[u + 1] - 1)) % 8 for u in (2, 4, 6, 8)]
    if base is not None:
        assert phases == list(base)
    response = []
    k = 0
    for i in range(5):
        start = period * i
        if i and word:
            k = (k + DELTA[word[i - 1]]) % 4
            response.append(r[start + 3] - r[start + 2])
        for channel, delta, bits in zip(
            phases, (0, 0, -2 * k, 2 * k), streams, strict=True
        ):
            for j in range(start + 15, start + period - 2):
                assert bits[j] == int(pulse[(j + channel + delta) % 8])
        if period == 64:
            # On each branch the pair of readings two contacts apart turns for
            # each matched origin, even when the full quartet agrees only in law.
            for j in range(15, 55, 5):
                x, y = sign(c, j), sign(c, j + 2)
                xx, yy = sign(c, start + j), sign(c, start + j + 2)
                assert (int(xx), int(yy)) == (
                    (int(x), int(y)),
                    (1 - int(y), int(x)),
                    (1 - int(x), 1 - int(y)),
                    (int(y), 1 - int(x)),
                )[k]
    return streams, response


def main_runs(lab):
    records = lab["rows"]
    choices = {"".join(w) for w in product("01", repeat=4)} | {"", "----", "1-1-"}
    assert set(records) == (choices if lab["bias"] else {"", "1111"})
    for w, row in records.items():
        streams, reply = forecast(
            lab, row, w, base=(0, 2, 0, 6) if lab["bias"] else (0, 0, 0, 0)
        )
        k = 0
        for i in range(5):
            if i and w:
                k = (k + DELTA[w[i - 1]]) % 4
                if lab["bias"]:
                    assert reply[i - 1] == (1, 1, 3, 3)[k]
            readings = readout(streams, 64 * i)
            if lab["bias"]:
                assert Counter(readings) == Counter(rotate(t, k) for t in 2 * X)
                assert sum(t[0] == t[2] for t in readings) == 4
                assert sum(t[0] == t[1] for t in readings) == (8, 4, 0, 4)[k]
                assert len(set(readout(streams, 64 * i, 1))) == 4
                assert len(set(readout(streams, 64 * i, 4))) == 2
            elif i == 0:
                assert Counter(readings) == {"0000": 4, "1111": 4}
        if lab["bias"] and w == "1111":
            start = readout(streams, 0)
            assert (
                sum(
                    rotate(t, 1) == s
                    for t, s in zip(start, readout(streams, 64), strict=True)
                )
                == 0
            )
    if lab["bias"]:

        def view(w):
            return records[w]["words"][0], records[w]["front"][0]

        assert all(
            view(w) == view("0000") for w in ("1000", "0100", "0010", "0001", "1-1-")
        )
        assert view("0001") != view("1001")


def probe(lab, test):
    assert set(test["rows"]) == {"".join(w) + "1" for w in product("01-", repeat=3)}
    scores = Counter()
    for w, row in test["rows"].items():
        assert row["key"] == w
        _, reply = forecast(lab, row, w, 32, (0, 2, 0, 6))
        k = 0
        for symbol, value in zip(w[:3], reply[:3], strict=True):
            k = (k + DELTA[symbol]) % 4
            assert value == (1, 1, 3, 3)[k]
        assert SIGNATURE[tuple(reply[2:])] == k
        scores[k] += 1
    return scores


def pole_runs(lab, test, feedback):
    assert lab["ids"] == test["ids"]
    names = set(DIRECT) | {"Z" + p + q for p, q in product("+-", repeat=2)}
    assert set(test["rows"]) == {name + w for name in names for w in ("1111", "0000")}
    assert set(feedback) == names
    fixed = {}
    for name in names:
        assert feedback[name] == ("1111" if name in DIRECT else "0000")
        for w in ("1111", "0000"):
            row = test["rows"][name + w]
            assert all(sum(row["stock"][j : j + 2]) == 6 for j in (2, 4, 6, 8))
            streams, _ = forecast(lab, row, w)
            for i in range(5):
                k = i % 4 if w == "1111" else 0
                sample = readout(streams, i * 64)
                measured = Counter(sample)
                target = X if name in DIRECT else Z[name[1]]
                angle = DIRECT.index(name) if name in DIRECT else 0
                if i == 0 or name in DIRECT or w == feedback[name]:
                    assert measured == Counter(rotate(t, k + angle) for t in 2 * target)
                if i < 4 and w == feedback[name]:
                    same = sum(t[1] == t[3] for t in sample)
                    assert (same == 4) == (w[i] == "1")
                if w == "1111":
                    fixed[name, i] = measured
    for z in "+-":
        assert fixed["Z" + z + "+", 0] == fixed["Z" + z + "-", 0]
        for p in "+-":
            observed = fixed["Z" + z + p, 1]
            assert len(observed) == 2 and set(observed.values()) == {4}
            for t in observed:
                assert (t[0] == t[2]) == (z == "+")
                assert (t[0] == t[1]) == (p == "+")
                assert (t[1] == t[3]) != (z == "+")
    for z in "+-":
        even = Counter(2 * Z[z])
        for p in "+-":
            name = "Z" + z + p
            assert all(fixed[name, i] == even for i in (0, 2, 4))
            flip = "+" if p == "-" else "-"
            assert fixed[name, 3] == fixed["Z" + z + flip, 1]
            assert all(t.count("1") % 2 == 1 for t in fixed[name, 1])
            assert all(
                t[1] == t[3] if z == "-" else t[1] != t[3] for t in fixed[name, 1]
            )
    for u in (0, 1):
        for v in (0, 1):
            assert (
                sum(
                    weight
                    for t, weight in (fixed["X+", 0] + fixed["X-", 0]).items()
                    if (t[0] == t[1]) == u and (t[1] == t[2]) == v
                )
                == 4
            )
    # Odd sector: the two comparisons can be reported together.
    for t in map("".join, product("01", repeat=4)):
        if t.count("1") % 2:
            for k in range(5):
                assert (
                    fixed["X+", k][t] + fixed["X-", k][t]
                    == fixed["Y+", k][t] + fixed["Y-", k][t]
                    == 2
                )
            assert t in fixed["X+" if t[0] == t[1] else "X-", 0]
            assert t in fixed["Y+" if t[1] == t[2] else "Y-", 0]


def main():
    mounting = {}
    for level in (2, 202):
        samples = load("arms" + str(level))
        assert len(samples) == 8
        for lab in samples:
            assert lab["level"] == level
            main_runs(lab)
            if not lab["priority_reversed"] and lab["bias"]:
                mounting[level, lab["side"]] = lab
        print(
            level,
            "verified",
            sum(len(record["rows"]) for record in samples),
            "original runs",
            flush=True,
        )
    assert len(mounting) == 4
    scores = Counter()
    panels = {(row["level"], row["side"]): row for row in load("poles")}
    tests = {(row["level"], row["side"]): row for row in load("probe")}
    assert panels.keys() == tests.keys() == mounting.keys()
    for key, lab in mounting.items():
        scores.update(probe(lab, tests[key]))
        pole_runs(lab, panels[key], tests[key]["feedback"])
        print(key, "probe, eight openings, feedback checked", flush=True)
    assert scores.total() == 108 and len(scores) == 4
    print("diagnosis", dict(sorted(scores.items())))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
