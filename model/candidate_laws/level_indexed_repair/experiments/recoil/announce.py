"""A funded second measurement of the directional history at station 3."""

from argparse import ArgumentParser
from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from accumulate import BLOCKS, GATE, readings, decode
from acquire import prepare, reserve, Settlement, advance_reserved, local

HERE = Path(__file__).resolve().parent
READERS = (0, 11)
CODES = sorted(
    (a, b, BLOCKS - a - b) for a in range(BLOCKS + 1) for b in range(BLOCKS + 1 - a)
)
BUDGETS = (2, 3, 4, 6, 9, 12, 18, 24, 36, 54, 81)


def digits(k):
    return [int(v) for v in f"{k:04b}"]


def record(a, cold, data, choice, budget, trained, forced=None, flip=False):
    science = [u for i in choice for u in data["menus"][i]]
    funding = Counter(science)
    funding[GATE] += 4 * budget
    z = reserve(cold, funding)
    gate_start = int(z.credit[GATE] + z.debit[GATE])
    for u in science:
        advance_reserved(z, {u: 1})
    # No information about the other homes or source grants enters this decision.
    count = Counter(int(b) % 8 for b in local(z, GATE, gate_start))
    own = [count[3 + data["intake"][GATE].index(v)] for v in data["near"][GATE]]
    triple = decode(own, trained)
    chosen = digits(CODES.index(tuple(triple))) if forced is None else list(forced)
    if flip:
        chosen[-1] ^= 1
    windows = {
        h: dict(
            startCredit=int(z.credit[h]),
            startEntry=int(z.credit[h] + z.debit[h]),
            frames=[],
        )
        for h in READERS
    }
    for bit in chosen:
        starts = z.credit + z.debit
        if bit:
            advance_reserved(z, {GATE: budget})
        else:
            for _ in range(budget):
                advance_reserved(z, {GATE: 1})
        for h in READERS:
            windows[h]["frames"].append(local(z, h, int(starts[h])).tobytes().hex())
    for h in READERS:
        windows[h].update(
            endCredit=int(z.credit[h]), endEntry=int(z.credit[h] + z.debit[h])
        )
    assert all(
        np.array_equal(val, expected)
        for val, expected in zip((z.stock, z.hand, z.sent), z.expected, strict=True)
    )
    return dict(gateCount=own, triple=triple, chosen=chosen, windows=windows)


def commission(zero, one):
    return {
        h: [
            [a, b]
            for a, b in zip(
                zero["windows"][h]["frames"], one["windows"][h]["frames"], strict=True
            )
        ]
        for h in READERS
    }


def receive(book, templates):
    # The receiver sees one uninterrupted local notebook and its start,
    # never the settlement stops between stages of the sender's program.
    raw = bytes.fromhex("".join(book["frames"]))
    pos = 0
    value = 0
    for first, second in templates:
        f, s = bytes.fromhex(first), bytes.fromhex(second)
        assert len(f) == len(s) > 0 and f != s
        bits = raw[pos : pos + len(f)]
        assert bits in (f, s)
        value = value * 2 + (bits == s)
        pos += len(f)
    assert pos == len(raw) == book["endEntry"] - book["startEntry"]
    assert sum(b % 8 >= 3 for b in raw) == book["endCredit"] - book["startCredit"]
    return CODES[value] if value < len(CODES) else None


def acquire():
    raw = (HERE / "accumulation-books.json.gz").read_bytes()
    data = json.loads(gzip.decompress(raw))
    a = prepare(0, seed=1901)
    cold = Settlement(a).advance()
    assert cold.fingerprint() == data["coldFingerprint"]
    training = data["runs"][0]
    choices = [0] * BLOCKS
    trained = readings(data, training["trial"])[0]
    tried = []
    for b in BUDGETS:
        zero = record(a, cold, data, choices, b, trained, forced=[0] * 4)
        one = record(a, cold, data, choices, b, trained, forced=[1] * 4)
        templates = commission(zero, one)
        distinguish = {
            h: [len(f) == len(s) > 0 and f != s for f, s in rows]
            for h, rows in templates.items()
        }
        tried.append(dict(budget=b, different=distinguish))
        if all(all(bits) for bits in distinguish.values()):
            break
    else:
        return dict(tested=tried, selected=None), {}
    runs = {}
    for choice in product(range(3), repeat=BLOCKS):
        obs = record(a, cold, data, choice, b, trained)
        truth = tuple(choice.count(j) for j in range(3))
        for h in READERS:
            assert receive(obs["windows"][h], templates[h]) == truth
        runs["".join(map(str, choice))] = obs
    flip = record(a, cold, data, choices, b, trained, flip=True)
    assert all(receive(flip["windows"][h], templates[h]) is None for h in READERS)
    books = dict(zero=zero, one=one, runs=runs, flipped=flip)
    examples = {
        k: {
            str(h): [v["startCredit"], v["endCredit"]]
            for h, v in runs[k]["windows"].items()
        }
        for k in ("0000", "1111", "2222")
    }
    return dict(
        protocolSHA256=sha256((HERE / "ANNOUNCEMENT.md").read_bytes()).hexdigest(),
        preparationSHA256=sha256(raw).hexdigest(),
        tested=tried,
        selected=b,
        grantsPerAnnouncement=4 * b,
        cases=len(runs),
        messages=len({tuple(c["triple"]) for c in runs.values()}),
        clockExamples=examples,
        lastBitControl="invalid at both receivers",
    ), books


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result, books = acquire()
    summary = json.dumps(result, indent=2) + "\n"
    raw = json.dumps(books, separators=(",", ":")).encode()
    path = HERE / "announcement.json"
    archive = HERE / "announcement-books.json.gz"
    if args.write:
        path.write_text(summary)
        archive.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert (
            path.read_text() == summary and gzip.decompress(archive.read_bytes()) == raw
        )
    print(result)
