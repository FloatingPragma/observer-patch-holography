"""Read all 33 changes on the reserve instrument with a common direction calibration."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "reserve.py"))
run = lab["run"]
centres = run["eligible"]
assigned = {u: v for v, u in run["design"]()[0].items()}
panel = sorted(set(centres) | set(assigned.values()))
FILE = HERE / "patterns.json.gz"


def patterns():
    for a, *coefficients in product(range(3), repeat=5):
        yield tuple(3 + (a + sum(c * ((i // 3**j) % 3)
                                  for j, c in enumerate(coefficients))) % 3
                    for i in range(len(centres)))


def acquire(radius, dist, reverse):
    from dataclasses import replace
    from engine import Settlement

    live = run["live"]
    prepare = run_path(str(live["LAB"] / "gap_cones.py"))["prepare_region"]
    bank, ix = prepare(83606, radius, dist)
    base = bank.a
    del bank
    ids = {2 * h + b: 2 * i + b for h, i in ix.items() for b in (0, 1)}
    stock, hand = base.stock.copy(), base.hand.copy()
    near = run["near"]
    for u, v in assigned.items():
        stock[ids[v]] = 0
        hand[ids[v]] = (near(v).index(u) + 1) % 3
        hand[ids[u]] = (near(u).index(v) + 1) % 3
    for w, k in run["design"]()[1].items():
        hand[ids[w]] = k
    digest = sha256()

    def measure(inputs, turn=None):
        start, ready = stock.copy(), hand.copy()
        for u, value in zip(centres, inputs, strict=True):
            start[ids[u]] = value
        if turn is not None:
            ready[ids[turn]] = near(turn).index(assigned[turn])
        test = Settlement(replace(base, stock=start, hand=ready))
        test.advance(limit=4, reverse=reverse)
        assert not test.settled
        logs = [test.words(ids[s]).tobytes().hex() for s in panel]
        test.advance(reverse=reverse)
        assert test.settled
        digest.update(test.fingerprint().encode())
        return logs

    trials = [measure(x) for x in patterns()]
    turns = [[measure([n if t == u else 4 for t in centres], u) for n in (4, 5)]
             for u in centres]
    return dict(trials=trials, turns=turns), digest.hexdigest()


def native(record):
    sys.path.insert(0, str(HERE.parents[3]))
    dist = run["live"]["certify"]((21, 26), 4)
    data, inner = acquire(21, dist, False)
    other, outer = acquire(26, dist, True)
    assert data == other
    raw = json.dumps(dict(data, inner=inner, outer=outer), sort_keys=True,
                     separators=(",", ":")).encode()
    if record and not FILE.exists():
        with FILE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
    print(len(raw), FILE.stat().st_size, sha256(raw).hexdigest())


def signal(words, sender, relay):
    """Only this one relay's first two intakes and their positive delimiters."""
    slot = sorted(run["near"](relay)).index(sender) + 3
    n = next(i for i, x in enumerate(words) if x < 3)
    assert n in (2, 3)
    start = n + n - 1
    end = next(i for i in range(start, len(words)) if words[i] < 3)
    assert 1 <= end - start <= 3 and end < 9
    return {(False, True): 3, (True, False): 4, (True, True): 5}[
        slot in words[:n], slot in words[start:end]
    ]


def decode(row):
    books = {t: bytes.fromhex(w) for t, w in zip(panel, row, strict=True)}
    gaps, high = lab["senders"]({t: books[t][:8] for t in centres})
    short = {t for t, _ in gaps}
    direct = tuple(4 + (t in high) - (t in short) for t in centres)
    remote = tuple(signal(books[assigned[t]][:9], t, assigned[t]) for t in centres)
    return direct, remote


def audit():
    lab["instrument"]()
    raw = gzip.decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == "6de4ffb254ab0edb1a3806c4bc068b93ba8a718e6bcb725eb2caa935e9b258b0"
    data = json.loads(raw)
    inputs = list(patterns())
    assert len(set(inputs)) == len(inputs) == 243
    for i, j in combinations(range(len(centres)), 2):
        counts = Counter((x[i], x[j]) for x in inputs)
        assert len(counts) == 9 and set(counts.values()) == {27}
    balanced = [x for x in inputs if sum(x) == 4 * len(centres)]
    assert all({x[i] for x in balanced} == {3, 4, 5} for i in range(len(centres)))
    for row, expected in zip(data["trials"], inputs, strict=True):
        assert decode(row) == (expected, expected)
    for i, (ordinary, extra) in enumerate(data["turns"]):
        pos = panel.index(assigned[centres[i]])
        assert ordinary[pos] == extra[pos]
        for n, row in ((4, ordinary), (5, extra)):
            direct, remote = decode(row)
            assert direct[i] == n and remote[i] == 5
    assert len(data["turns"]) == len(centres)
    return len(inputs), len(balanced), len(centres)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Enable assertions. Use --native to replay both regions.")
    if sys.argv[1:]:
        native("--record" in sys.argv)
    print(audit())
