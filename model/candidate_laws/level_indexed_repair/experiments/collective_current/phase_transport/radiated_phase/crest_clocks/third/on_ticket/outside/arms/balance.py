"""What the two pilot readings identify about the initial stock and two feeds."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "intakes.py"))
PROOF, LAB = READER["PROOF"], READER["LAB"]
ARMS = ((19, 34), (21, 36))
PINS = {19: 8, 21: 8, 38: 61, 34: 19, 36: 21}


def read(site, pilot):
    """The detector sees its own book only."""
    gap = READER["read"](site, pilot)
    assert gap in (1, 2, 3)
    return 3 - gap


def incident(sites, active, near, far):
    """Check the unmarked incident tickets, independently of the clock reading."""
    if active == 0:
        return
    if active == far:
        assert sites[far][0] == (True, near, 0)
    # When 8 starts with two units it also pays 21 immediately.
    # This can label the return before the incoming unit is read.
    prefix = []
    for sent, v, mark in sites[near]:
        if sent:
            break
        prefix.append((v, mark))
    expected = [(far, 0)] if active == far else []
    if near == 21 and sites[8][0][0]:
        expected.append((8, 16))
    assert sorted(prefix) == sorted(expected)
    label = 16 if (8, 16) in prefix else 0
    assert sites[near][len(prefix)] == (True, 8, label)
    assert next(mask for sent, p, mask in sites[8] if not sent and p == near) == label
    return label


def settings():
    return product(range(3), (0, *ARMS[0]), (0, *ARMS[1]))


def expected(stock, x, y):
    return min(2, stock + bool(x) + bool(y))


def proof():
    chart, _ = PROOF["load"]()
    inner = PROOF["local"](chart)
    for s, x, y in settings():
        population = {8: s, **{v: 2 for v in (x, y) if v}}
        arrivals = PROOF["enclose"](inner, 21, PINS, population)
        assert PROOF["valid"](arrivals, 3 - expected(s, x, y), unique=False)


def load():
    raw = lzma.decompress((HERE / "balance.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == "8d320b1eb9c074cbf1e25fbe24def4b8f15b0d8747f8b678bfe6f4d7e94cb970"
    return json.loads(raw)


def readings(books):
    return tuple(read(books[str(h)], p) for h, p in LAB["CLOCK"].items())


def through_report(book):
    word = bytes.fromhex(book[3])
    j = next(i for i, t in enumerate(word) if t % 8 >= 3 and t >> 3 & 16)
    return word[:j + 1]


def check():
    proof()
    data = load()
    assert len(data) == 56
    flags = Counter()
    for seed in LAB["SEEDS"]:
        same = {}
        for s, x, y in settings():
            books, _ = data[f"{seed}/{s}/{x}/{y}"]
            sites = LAB["match"](books)
            target = expected(s, x, y)
            assert readings(books) == (target, target)
            for active, arm in zip((x, y), ARMS):
                if active:
                    flags[incident(sites, active, *arm)] += 1
            if target == 1:
                same[s, x, y] = books
        changed, _ = data[f"{seed}/changed"]
        assert readings(changed) == (1, 1)
        same["changed"] = changed
        assert len(same) == 6
        for h in ("0", "10"):
            assert len({through_report(b[h]) for b in same.values()}) == 1
        pairs = {k: (b["0"][3], b["10"][3]) for k, b in same.items()}
        assert len(set(pairs.values())) == (6 if seed == 31000 else 5)
        if seed == 31001:
            assert pairs[0, 19, 0] == pairs[0, 34, 0]
    assert flags == {0: 60, 16: 12}
    print("54 settings, both counters agree. Two false positives on turning 8.")
    print("Incoming payments by mark", flags)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
