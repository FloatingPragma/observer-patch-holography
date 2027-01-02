"""Acquire the receipt-gated commands with the reference C service.

The default compares an existing archive. --record only creates a missing one.
"""

from dataclasses import replace
from graphlib import TopologicalSorter
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import ctypes
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FILE = HERE / "orders.json.gz"
PANELS = ((5, False), (202, False), (202, True))
PROGRAMS = (
    "RR",
    "F",
    "FF",
    "T",
    "L",
    "J",
    "TL",
    "LT",
    "JJ",
    "TJ",
    "JT",
    "TJLJ",
    "TTTT",
    "K",
)
ENROLLED = (54, 3, 14, 1)


def permissions(bank, lane, limits):
    """Serialize this lane while preserving payer order and receiver priority."""
    tasks = TopologicalSorter()
    inbox = {}
    for i in np.flatnonzero(bank.stock[lane : bank.a.sink : 2] > 1):
        h = 2 * int(i) + lane
        count = min(limits.get(h, 3), int(bank.stock[h]) - 1)
        for j in range(count):
            job = h, j
            tasks.add(job)
            if j:
                tasks.add(job, (h, j - 1))
            v = int(bank.near[h, (int(bank.hand[h]) + j) % 3])
            if v != bank.a.sink:
                group = inbox.setdefault(v, {})
                assert h not in group
                group[h] = job
    for v, jobs in inbox.items():
        by_priority = [jobs[h] for h in bank.priority[v] if h in jobs]
        assert len(by_priority) == len(jobs)
        for a, b in zip(by_priority, by_priority[1:]):
            tasks.add(b, a)
    # A cycle would make a faithful serial replay impossible. Fail in that case.
    return [h for h, j in tasks.static_order()]


def mounted(kernel, bank, senders):
    view = kernel["View"](*(getattr(bank, k).ctypes.data for k in kernel["FIELDS"]))
    ops = np.array(senders, dtype=np.int32)
    assert len(ops) and min(ops) >= 0
    code = kernel["native"]().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        ops.ctypes.data,
        len(ops),
    )
    if code:
        raise RuntimeError(f"Native command failed with code {code}")


def check_funding(kernel, b):
    """Clear an independent queue from the paused balances without new units."""
    assert b.stock.sum() == b.a.stock.sum() and b.stock.min() >= 0
    n, d, sent = b.stock.copy(), b.hand.copy(), np.zeros_like(b.sent)
    status = kernel["native"]().settle(
        b.a.sink + 1,
        b.near.ctypes.data,
        n.ctypes.data,
        d.ctypes.data,
        -1,
        sent.ctypes.data,
    )
    assert status == 0
    assert all(
        np.array_equal(x, y)
        for x, y in zip((n, d, b.sent + sent), b.expected, strict=True)
    )


def exterior(b, sites):
    """Compare all compact words of all working sites except the seven."""
    lengths = b.credit + b.debit
    lengths[list(sites)] = 0
    tape = b.tape.copy()
    for u in sites:
        tape[b.start[u] : b.start[u + 1]] = 0
    return sha256(lengths.astype("<i8").tobytes() + tape.tobytes()).hexdigest()


def shot(lab, opening, nodes, units, panel, reverse, program, read_clock=None):
    bank = type(opening)(opening.a)
    sites = tuple(nodes[u] for u in units)
    u, c, b, h, v, d, w = sites
    audience = [nodes[k] for k in panel]
    cuts = []
    kernel = lab["K"]

    def stop():
        cuts.append([int(n) for n in (bank.credit[audience] + bank.debit[audience])])

    def release():
        assert not bank.settled
        bank.advance(limit=1, reverse=reverse)
        stop()

    def has(receiver, payer, start):
        code = 3 + list(bank.priority[receiver]).index(payer)
        return code in bank.words(receiver)[start:]

    for _ in range(4):
        release()
    for command in program:
        # From the complete S intake through the next P intake.
        release()
        release()
        limits = {}
        if command in "TJK":
            limits[b] = 2
        if command in "LJK":
            limits[w] = 1
        if command == "R":
            release()
            release()
        else:
            # Replace exactly two half-services. The next native advance
            # therefore resumes on the same lane, with no change to progress.
            mounted(kernel, bank, permissions(bank, 0, limits))
            stop()
            before_b, before_w = len(bank.words(b)), len(bank.words(w))
            mounted(kernel, bank, permissions(bank, 1, {}))
            stop()
            # Decisions use two local contact tests in the last intake only.
            follow = []
            if command in "TJ" and has(b, c, before_b):
                follow.extend((b, h))
            if command in "LJ" and has(w, d, before_w):
                follow.extend((w, c))
            if follow:
                mounted(kernel, bank, follow)
        stop()
    # Each bid is on its own fork. The original stays unmodified.
    offers = [lab["PRICE"]["purchase"](bank, q, False) for q in sites]
    for _ in range(23 - 4 - 4 * len(program)):
        release()
    check_funding(kernel, bank)
    if read_clock is not None:
        read_clock(bank)
    books = [bank.words(i).tobytes().hex() for i in audience]
    return [cuts, books, offers], exterior(bank, sites)


def acquire(where):
    ex = run_path(str(where / "passive_run.py"))
    lab = ex["LAB"]
    openings = ex["openings"]()
    out = {}
    for level, rev in PANELS:
        base, nodes, units, shifts, _ = ex["prepare"](level, rev)
        # The chart labels determine who is archived, never who receives a job.
        audience = tuple(units) + tuple(
            sorted(
                {
                    2 * int(base.a.names[j // 2]) + int(j % 2)
                    for u in units
                    for j in base.near[nodes[u]]
                }
                - set(units)
            )
        )
        assert len(audience) == 14 and set(audience).issubset(nodes)
        for flip in (False, True):
            priority = (
                base.a.priority[:, ::-1].copy() if flip else base.a.priority.copy()
            )
            group = {}
            for i in ENROLLED:
                amounts, doors = openings[i]
                local = [(k + j) % 3 for k, j in zip(doors, shifts, strict=True)]
                original = ex["FULL"]["launch"](base, nodes, units, amounts, local)
                opening = type(original)(
                    replace(
                        original.a,
                        sources=[],
                        priority=priority,
                        mask=np.zeros_like(original.a.mask),
                    )
                )
                rows, digests = {}, set()
                for word in PROGRAMS:
                    record, digest = shot(
                        lab, opening, nodes, units, audience, rev, word
                    )
                    rows[word] = record
                    digests.add(digest)
                assert len(digests) == 1 and rows["RR"] == rows["FF"]
                group[i] = [digests.pop(), rows]
            key = f"{level}/{int(rev)}/{int(flip)}"
            out[key] = audience, group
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
    print(
        len(data),
        "bytes raw,",
        FILE.stat().st_size,
        "compressed,",
        sha256(data).hexdigest(),
    )
