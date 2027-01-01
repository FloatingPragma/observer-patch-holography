"""Predict a work histogram from P's counts. Check every copied payment."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "check_single.py"))
C = SOURCE["C"]
DIGEST = "7e37f90a90cee6a0dca2690064809a5d1b80c0e794ccf8fb6db2927380b49037"


def sign(p):
    """One outer four-unit test, after reducing the input count modulo eight."""
    return sum(map(int, ("10100100" * 2)[p % 8 : p % 8 + 4])) - 1


def predicted(j, m, n):
    """Branch with j buyer payments and m near and n outer extra units."""
    return sign(j + m + 3 * n)


def cuts(lab, row, send):
    # Reconstruct the ten local balances and next doors. Synchronize by H's
    # completed triple, with no estimate of time between two triples.
    stock = row["stock"] + [0]
    hand = lab["hand"][:]
    for j in range(1, 151):
        for side in (0, 1):
            for u, i in enumerate(lab["ids"]):
                if i % 2 != side:
                    continue
                n = min(stock[u] - 1, 3)
                if u < 2:
                    assert n == 3
                for _ in range(n):
                    stock[send[u][hand[u]]] += 1
                    stock[u] -= 1
                    hand[u] = (hand[u] + 1) % 3
        if j in (64, 128):
            stock[row["pulses"][j // 64 - 1]] += 1
        if j >= 143:
            yield j, stock, hand


def replay(send, take, bank, door, end, record):
    stock, hand = bank.copy(), door.copy()
    posts = defaultdict(bytearray)

    def issue(u):
        assert stock[u] > 1
        k = hand[u]
        hand[u] = (k + 1) % 3
        v = send[u][k]
        stock[u] -= 1
        stock[v] += 1
        posts[u].append(k)
        if v != 10:
            posts[v].append(3 + take[v].index(u))

    def compare(key):
        assert {str(u): w.hex() for u, w in posts.items()} == record[key]
        posts.clear()

    for gate, key in ((False, "clear"), (True, "test")):
        if gate and end:
            for i in (6, 8):
                stock[i + int(end == "outer")] += 4
        while max(stock[6:10]) > 1:
            for u in range(6, 10):
                if stock[u] > 1:
                    issue(u)
        compare(key)

    fresh = 0
    for _ in range(1026):
        if stock[1] == 1:
            stock[1] += 1
            fresh += 1
        issue(1)
    compare("jobs")
    assert stock[1] == 1 and fresh == record["fresh"] > 0 and hand[1] == door[1]
    return hand[6:]


def run(lab, row, samples):
    C["replay"](lab, row, "", 64)
    stamps = C["buyer"](lab, row, 0, 160)[0]
    phase = SOURCE["INDEX"][tuple(SOURCE["p_read"](stamps, i) for i in (16, 80))]
    shift = {6: 1, 9: -3}[row["pulses"][1]]
    agreement = SOURCE["M"][(phase + 1 + shift) % 8]
    ids = lab["ids"] + [lab["sink"]]
    send = [[ids.index(v) for v in line] for line in lab["near"]]
    take = [[ids.index(v) for v in line if v >= 0] for line in lab["priority"]]
    grants = Counter(row["pulses"][:2])
    grants.update({i: row["stock"][i] - 1 for i in range(6, 10)})
    savings = []
    for (j, bank, door), tests in zip(cuts(lab, row, send), samples, strict=True):
        assert tests.keys() == {"", "outer", "near"}
        hands = {
            key: replay(send, take, bank, door, key, record)
            for key, record in tests.items()
        }
        assert hands["outer"] == hands["near"]
        w = tests[""]["fresh"] - tests["outer"]["fresh"]
        assert tests[""]["fresh"] - tests["near"]["fresh"] == w + 2
        assert w == sum(predicted(j, grants[i], grants[i + 1]) for i in (6, 8))
        # Compare the prices against P's future differences in free service.
        i = j + (1 if lab["side"] == 1 else 4)
        assert stamps[i + 4] - stamps[i] == 6 + w
        savings.append(w)
    assert Counter(savings) == Counter(
        {0: agreement // 2, 1: 8 - agreement, 2: agreement // 2}
    )
    assert sum(savings) == 8 and sum((w - 1) ** 2 for w in savings) == agreement
    return agreement


def check():
    raw = decompress((HERE / "prices.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    total = changed = 0
    for case, archive in zip(C["load"]("one_unit"), json.loads(raw), strict=True):
        lab = next(
            x
            for x in C["load"]("arms" + str(case["level"]))
            if x["side"] == case["side"]
            and not x["priority_reversed"]
            and not x["bias"]
        )
        assert lab["ids"] == case["ids"]
        assert set(archive) == {k for k, r in case["rows"].items() if r["pulses"]}
        for d in range(-3, 5):
            pair = []
            for cmd in ("near", "outer"):
                name = f"{cmd}{d}"
                pair.append(run(lab, case["rows"][name], archive[name]))
                total += 8
            assert sum(pair) == 8
            if d == 2:
                assert pair == [0, 8]
            changed += pair[0] != pair[1]
    assert (total, changed) == (512, 24)
    return total, changed


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
