"""Two clocks on one book, then two books joined by actual tickets."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import islice
import json
from math import lcm
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "design.py"))
R = run_path(str(HERE.parent / "read.py"))
PIN = "4fee0546c59deb601f99abae0a8044b88ef4fe7993f945f66b356b1d1d4006da"


def archive():
    data = (HERE / "echoes.json.gz").read_bytes()
    assert sha256(data).hexdigest() == PIN
    rows = json.loads(gzip.decompress(data))
    assert [(r["seed"], r["reverse"]) for r in rows] == [
        (s, f) for s in G["SEEDS"] for f in (False, True)]
    for row in rows:
        assert [(t["drop"], tuple(t["extra"])) for t in row["trials"]] == G["CASES"]
    return rows


def train(history):
    """Shortest period fitting all 110 observations with at least two copies."""
    assert len(history) == 110
    for p in range(1, len(history)//2+1):
        if history[p:] == history[:-p]:
            return history[-p:]
    return ()


def presence(book, u, payers, count):
    """One local book only. A complete dispatch separates successive intakes."""
    rows = list(islice(R["blocks"]({u: book}, u, True), count))
    assert len(rows) == count and all(len(sent) == 3 for _, sent in rows)
    return {v: tuple(int(v in received) for received, _ in rows) for v in payers}


def calibrate(bits, origin):
    return {v: train(stream[origin-109:origin+1]) for v, stream in bits.items()}


def transfers(bits, origin, calibration, n):
    for v, stream in bits.items():
        template = calibration[v]
        test = stream[origin+1:origin+1+n]
        assert len(test) == n
        if not template or any(x != template[i % len(template)] for i, x in enumerate(test)):
            return False
    return True


def table(calibration):
    """The clock sees two trailing windows, with no ticket numbers."""
    period = lcm(*(len(w) for w in calibration.values()))
    by_pair = {}
    for step in range(period):
        key = tuple(w[step % len(w):]+w[:step % len(w)] for w in calibration.values())
        assert key not in by_pair
        by_pair[key] = step
    return by_pair


def read(bits, calibration, index, by_pair):
    windows = tuple(bits[v][index+1-len(w):index+1] for v, w in calibration.items())
    return by_pair[windows]


def connections(p, q, count):
    """Connect step lengths that must describe the very same local gap."""
    groups = list(range(p+q))
    for k in range(count):
        a, b = groups[k % p], groups[p+k % q]
        groups = [a if i == b else i for i in groups]
    return len(set(groups))


def check():
    scores = Counter()
    for row in R["archive"]():
        for name, trial in row["trials"].items():
            books, _ = R["tickets"](row, trial)
            bits = presence(books[527], 527, (520, 524), 320)
            # Stream index 70 lies between dispatches 70 and 71.
            calibration = calibrate(bits, 179)
            passed = transfers(bits, 179, calibration, 140)
            shape = tuple(len(w) for w in calibration.values())
            scores[name.split("/")[0], shape, passed] += 1
    for row in archive():
        control = {}
        for trial in row["trials"]:
            books, _ = R["tickets"](row, trial)
            for u, pair in G["PAYERS"].items():
                bits = presence(books[u], u, pair, G["TURNS"])
                base = G["ANCHOR"]-1
                calibration = calibrate(bits, base)
                passed = transfers(bits, base, calibration, G["HOLD"])
                shape = tuple(len(w) for w in calibration.values())
                key = u, tuple(trial["extra"])
                if trial["drop"] is None:
                    control[key] = bits
                elif trial["drop"] == 32:
                    assert bits == control[key]
                scores[u, trial["drop"], shape, passed] += 1
    return dict(scores)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
