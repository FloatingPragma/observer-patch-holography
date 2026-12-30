"""Settle all sixteen source choices on each of three complete Level 0 mountings."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE / "order.py"))
RUN = run_path(str(HERE / "loop_runs.py"))
NATIVE = RUN["NATIVE"]
RING = TEST["RING"]


def prepare(order, bits, seed=31000, ring=RING):
    a = NATIVE["prepare"](level=0, seed=seed, stock=4, placement=1)
    a.mask.fill(0)
    a.sources = [h for h in ring if h % 2 == 0]
    for k, u in enumerate(a.sources):
        a.mask[u] = bits & (1 << k)
    for i, u in enumerate(ring):
        plus, minus = TEST["neighbours"](i, ring)
        a.hand[u] = a.near[u].tolist().index(plus if order == "reversed" else minus)
        first = [plus, minus] if order == "opposed" else [minus, plus]
        third, = [v for v in a.priority[u] if v not in first]
        a.priority[u] = first + [third]
    return a


def settle(a):
    parent = NATIVE["Settlement"](a).advance()
    assert parent.settled
    assert parent.fingerprint() == NATIVE["Settlement"](a).advance(reverse=True).fingerprint()
    for name, value in NATIVE["run"](a).items():
        assert np.array_equal(value, getattr(parent, name)), name
    sites = [[a.near[h].tolist(), a.priority[h].tolist(), parent.words(h).tobytes().hex()]
             for h in range(38)]
    return parent, sites


def survey(bank, sites, q):
    """Check all internal words and store the six door counts and digest per station."""
    measurements = []
    for source in RING:
        tape = RUN["purchase"](bank, source, q, False)
        assert RUN["purchase"](bank, source, q, True) == tape
        words = [bytes.fromhex(seq) for seq in tape]
        rows = []
        for h, data in enumerate(words):
            slots = bytes(w % 8 for w in data)
            totals = [slots.count(k) for k in range(6)]
            assert sum(totals) == len(data)
            for k, v in enumerate(sites[h][0]):
                if v < 38:
                    incoming = sites[v][1].index(h) + 3
                    assert bytes(t >> 3 for t in data if t % 8 == k) == bytes(
                        t >> 3 for t in words[v] if t % 8 == incoming)
            rows.append([totals, sha256(data).hexdigest()])
        measurements.append(rows)
    return measurements


def capture():
    assert NATIVE["VERSION"] == "level_indexed_repair/0.1"
    result = {}
    for order in TEST["ORDERS"]:
        trials = []
        for bits in range(16):
            bank, sites = settle(prepare(order, bits))
            trials.append(sites)
        purchases = {str(q): survey(bank, sites, q) for q in TEST["DOSES"]}
        result[order] = dict(trials=trials, purchases=purchases)
        print(order, flush=True)
    return json.dumps(result, sort_keys=True, separators=(",", ":")).encode()


def decisive():
    """Direct checks on surviving doses, in addition to the count proof."""
    for order, seed, doses in (("opposed", 31001, (6,)), ("reversed", 31000, (10, 16))):
        bank, sites = settle(prepare(order, 15, seed))
        for q in doses:
            payments = {str(q): survey(bank, sites, q)}
            d = TEST["issues"](dict(enumerate(sites)), payments, q)
            w = TEST["LAB"]["prices"](d, TEST["edges"](), q)
            gap = -TEST["LAB"]["disagreement"](TEST["PATH"], w)
            assert gap == {6: 172581218727, 10: -164964315366, 16: -37987848114}[q]
            print(order, seed, q, gap)


def transfer():
    assert NATIVE["VERSION"] == "level_indexed_repair/0.1"
    result = []
    for seed in range(31001, 31009):
        bank, sites = settle(prepare("opposed", 15, seed))
        purchases = {str(q): survey(bank, sites, q) for q in (96, 192)}
        result.append([seed, sites, purchases])
    return json.dumps(result, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--other"], ["--other", "--record"]):
        raise SystemExit("Enable assertions. Use [--other] [--record] to create a missing archive.")
    other = "--other" in sys.argv
    if other:
        decisive()
    raw = transfer() if other else capture()
    file = HERE / "other.json.xz" if other else TEST["FILE"]
    if "--record" in sys.argv:
        with file.open("xb") as dst:
            dst.write(lzma.compress(raw))
    assert lzma.decompress(file.read_bytes()) == raw
    print(file.stat().st_size, sha256(file.read_bytes()).hexdigest(), sha256(raw).hexdigest())
