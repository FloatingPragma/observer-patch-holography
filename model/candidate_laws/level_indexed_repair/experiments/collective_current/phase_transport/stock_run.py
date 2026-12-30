"""Check the ordinary preparations against an advance of two first payments."""

from collections import Counter
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "stock.py"))
terminal = run_path(str(HERE / "acquire.py"))["terminal"]


def opening(a, r, via, end):
    stock, hand = a.stock.copy(), a.hand.copy()
    stock[r] -= 1
    stock[end] += 1
    for station in (r, via):
        hand[station] = (hand[station] + 1) % 3
    return replace(a, stock=stock, hand=hand)


def rank(a, dest, payer):
    return int(np.flatnonzero(a.priority[dest] == payer).item())


def scan(base):
    a = base.a
    for r in range(0, a.sink, 2):
        via = int(a.near[r, a.hand[r]])
        end = int(a.near[via, a.hand[via]])
        if a.sink in (via, end) or r == end:
            continue
        slot = rank(a, end, via)
        j, event = reader["forecast"](base.words(via).tobytes(), base.words(end).tobytes(), slot)
        kind = "stop"
        if event is not None:
            dest = int(a.near[end, event[1]])
            kind = "sink" if dest == a.sink else "back" if dest == via else "onward"
        yield r, via, end, slot, kind, j, event


def checkpoints(base, advanced, r, via, end, j, event):
    """Independent work in reverse order. Include both sides of the forecast."""
    from engine import Settlement

    a = base.a
    first = Settlement(a)
    second = Settlement(advanced.a)
    step = 1 if a.level in (0, 1) else 257
    times = set(range(0, int(base.progress[0]) + 3, step))
    times.update((2 * j + 1, 2 * j + 2, 2 * j + 3))
    if event:
        n, k = event
        times.update((2 * n, 2 * n + 1))
    correction = np.zeros_like(base.sent)
    for i in (r, via):
        correction[i, a.hand[i]] = 1
    # Compare against the ordinary count both now and one visit later.
    pending = {}
    t = 0
    for now in sorted(times | {i + 2 for i in times}):
        for bank in (first, second):
            if now > t and not bank.settled:
                bank.advance(limit=now - t, reverse=True)
        if now in pending:
            assert (pending.pop(now) <= first.sent).all()
        if now in times:
            fixed = second.sent + correction
            assert (first.sent <= fixed).all()
            pending[now + 2] = fixed
            if event is None:
                assert np.array_equal(first.sent[end], second.sent[end])
            if event and now in (2 * n, 2 * n + 1):
                assert second.sent[end, k] == n + int(now == 2 * n + 1)
                assert first.sent[end, k] == n
        t = now
    for bank, original in ((first, base), (second, advanced)):
        if not bank.settled:
            bank.advance(reverse=True)
        assert bank.fingerprint() == original.fingerprint()


def compare(base, advanced, exclude):
    """Count changed books and payload changes on otherwise identical words."""
    off = labels = 0
    for h in range(base.a.sink):
        if h in exclude or not base.a.active[h]:
            continue
        left, right = base.words(h), advanced.words(h)
        if np.array_equal(left, right):
            continue
        if not np.array_equal(left & 7, right & 7):
            off += 1
        else:
            labels += 1
    return off, labels


def run(level):
    from engine import prepare, Settlement, VERSION

    assert VERSION == "level_indexed_repair/0.1"
    a = prepare(level)
    base = Settlement(a).advance()
    paths = list(scan(base))
    counts = Counter(row[4] for row in paths)
    preset = {len(paths) * i // 3 for i in range(3)}
    selected = preset | {next(i for i, row in enumerate(paths) if row[4] == c) for c in counts}
    checks = []
    for i in sorted(selected):
        r, via, end, slot, kind, j, event = paths[i]
        trial = Settlement(opening(a, r, via, end)).advance()
        terminal(base, trial)
        checkpoints(base, trial, r, via, end, j, event)
        off, labels = compare(base, trial, {r, via, end})
        ticket = None
        if kind in ("back", "onward"):
            n, k = event
            dest = int(a.near[end, k])
            inlet = rank(a, dest, end)
            word = trial.words(dest)
            last = int(np.flatnonzero((word & 7) == inlet + 3)[n])
            altered = not np.array_equal(word & 7, base.words(dest) & 7)
            ticket = a.address(dest), inlet, word[:last + 1].tobytes().hex(), altered
        design = a.address(r), a.address(via), a.address(end), slot, kind, i in preset
        checks.append((design, (trial.fingerprint(), off, labels), base.words(via).tobytes().hex(),
                       base.words(end).tobytes().hex(), trial.words(end).tobytes().hex(), ticket))
        del trial
    print(level, counts, len(checks), flush=True)
    return level, base.fingerprint(), counts, checks


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record only on first acquisition.")
    sys.path.insert(0, str(HERE.parents[2]))
    raw = json.dumps([run(level) for level in (*range(6), 202)], separators=(",", ":")).encode()
    file = reader["FILE"]
    print(reader["verify"](raw))
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())
