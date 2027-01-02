"""Run 24 different permutations on the same circuit. Calls the native C service."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE / "native_orders.py"))
FILE = HERE / "mix.json.gz"
WORDS = (
    "GG T J F L G TT TJ TF TG JG FG LG GT GJ GF GL " "TTG TJG TFG TGT TGJ TGF TGL"
).split()


def trial(lab, source, nodes, labels, reverse, word, read_clock=None):
    # No input label or forecast table is available to the controller.
    bank = type(source)(source.a)
    kernel = lab["K"]
    seats = [nodes[int(j)] for j in labels]
    u, c, b, h, v, d, w = seats[:7]
    cuts = []

    def mark():
        cuts.append((bank.credit[seats] + bank.debit[seats]).tolist())

    def free():
        assert not bank.settled
        bank.advance(limit=1, reverse=reverse)
        mark()

    def send(payers):
        OLD["mounted"](kernel, bank, payers)

    for _ in range(4):
        free()
    for op in word:
        free()
        early_b, early_w = cuts[-1][2] - cuts[-2][2], cuts[-1][6] - cuts[-2][6]
        free()
        caps = {}
        if op in "TJG":
            caps[b] = 2
        if op in "LJG":
            caps[w] = 1
        send(OLD["permissions"](bank, 0, caps))
        mark()
        send(OLD["permissions"](bank, 1, {}))
        mark()
        if op == "G":
            # Two independent local tests. Count entries in specified blocks.
            late_b = cuts[-1][2] - cuts[-2][2]
            first = early_b + late_b == 1
            second = early_w == 1
        else:
            first = op in "TJ" and (
                3 + list(bank.priority[b]).index(c) in bank.words(b)[cuts[-2][2] :]
            )
            second = op in "LJ" and (
                3 + list(bank.priority[w]).index(d) in bank.words(w)[cuts[-2][6] :]
            )
        if first:
            send((b, h))
        if second:
            send((w, c))
        mark()
    offers = [lab["PRICE"]["purchase"](bank, seat, False) for seat in seats[:7]]
    for _ in range(19 - 4 * len(word)):
        free()
    OLD["check_funding"](kernel, bank)
    if read_clock is not None:
        read_clock(bank)
    books = [bank.words(i).tobytes().hex() for i in seats]
    return [cuts, books, offers], OLD["exterior"](bank, seats[:7])


def acquire(where):
    ex = run_path(str(where / "passive_run.py"))
    old = json.loads(decompress((HERE / "orders.json.gz").read_bytes()))
    starts = ex["openings"]()
    out = {}
    for level, rev in OLD["PANELS"]:
        base, nodes, units, shifts, _ = ex["prepare"](level, rev)
        for flip in (0, 1):
            key = f"{level}/{int(rev)}/{flip}"
            labels, ref = old[key]
            assert tuple(labels[:7]) == tuple(units)
            priority = (
                base.a.priority[:, ::-1].copy() if flip else base.a.priority.copy()
            )
            panel = {}
            for i in OLD["ENROLLED"]:
                amounts, doors = starts[i]
                local = [(s + d) % 3 for s, d in zip(shifts, doors, strict=True)]
                parent = ex["FULL"]["launch"](base, nodes, units, amounts, local)
                source = type(parent)(
                    replace(
                        parent.a,
                        mask=np.zeros_like(parent.a.mask),
                        priority=priority,
                        sources=[],
                    )
                )
                rows, digests = {}, set()
                for word in WORDS:
                    rows[word], digest = trial(
                        ex["LAB"], source, nodes, labels, rev, word
                    )
                    digests.add(digest)
                assert digests == {ref[str(i)][0]}
                panel[i] = [digests.pop(), rows]
            out[key] = panel
            print("Acquired", key, flush=True)
    return json.dumps(out, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    where = (
        HERE.parents[1]
        / "experiments/collective_current/phase_transport/half_rate/independent_time"
    )
    data = acquire(where)
    if "--record" in sys.argv and not FILE.exists():
        FILE.write_bytes(compress(data, mtime=0))
    assert decompress(FILE.read_bytes()) == data
    print(len(data), FILE.stat().st_size, sha256(data).hexdigest())
