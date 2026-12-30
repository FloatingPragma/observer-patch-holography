"""Replay both orders of the shared-vertex test on the bounded Level 202 chart."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "loop_runs.py"))["NATIVE"]
TEST = run_path(str(HERE / "triple.py"))
PANEL = sorted(TEST["CONTACTS"].keys() | TEST["BITS"].keys())


def prepare(arm, bits):
    a = LAB["prepare"](level=202, seed=31000, stock=1, placement=1)
    assert a.sink == 6452 and all(a.active[PANEL])
    a.stock[PANEL] = 4
    a.mask.fill(0)
    a.sources = list(TEST["BITS"])
    for h, bit in TEST["BITS"].items():
        a.mask[h] = bits & bit
    first = {3: 10, 25: 12, 5: 14, 29: 16, 7: 0}
    incoming = {0: TEST["CENTRE"][arm], 10: (25, 3), 12: (5, 25), 14: (29, 5), 16: (7, 29)}
    if arm == 1:
        first.update({3: 0, 25: 10, 5: 12})
        incoming.update({10: (3, 25), 12: (25, 5)})
    if arm == 2:
        first.update({5: 0, 29: 14, 7: 16})
        incoming.update({14: (5, 29), 16: (29, 7)})
    for h, target in first.items():
        a.hand[h] = a.near[h].tolist().index(target)
    for h, row in incoming.items():
        a.priority[h] = list(row) + [v for v in a.priority[h] if v not in row]
    return a


def shot(arm, bits):
    a = prepare(arm, bits)
    bank = LAB["Settlement"](a).advance()
    assert bank.settled
    assert bank.fingerprint() == LAB["Settlement"](a).advance(reverse=True).fingerprint()
    for name, value in LAB["run"](a).items():
        assert np.array_equal(value, getattr(bank, name)), name
    books = {h: [a.address(h), a.near[h].tolist(), a.priority[h].tolist(),
                 bank.words(h).tobytes().hex()] for h in PANEL}
    return [books, sha256(bank.tape.tobytes()).hexdigest()]


def capture():
    assert LAB["VERSION"] == "level_indexed_repair/0.1"
    trials = []
    for arm in range(3):
        group = []
        for bits in range(32):
            group.append(shot(arm, bits))
            if bits % 8 == 7:
                print(arm, bits + 1, flush=True)
        trials.append(group)
    return json.dumps(trials, separators=(",", ":"), sort_keys=True).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a missing archive.")
    raw = capture()
    file = TEST["FILE"]
    if sys.argv[1:]:
        with file.open("xb") as dst:
            dst.write(lzma.compress(raw))
    assert lzma.decompress(file.read_bytes()) == raw
    print(file.stat().st_size, sha256(file.read_bytes()).hexdigest(), sha256(raw).hexdigest())
