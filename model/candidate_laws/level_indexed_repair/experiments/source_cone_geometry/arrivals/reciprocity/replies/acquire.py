"""Run three observer roles on a complete sphere. Only the local reply writer is added."""

from dataclasses import replace
import gzip
from hashlib import sha256
import itertools
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from engine import VERSION, Settlement, prepare

STATIONS = (492, 1838, 1026)
WAITS = (0, 3, 9, 21)


def experiment(a, caller, responder, reverse, waits, at=0):
    """Release each reply as soon as its local receipt arrives, before any more issues."""
    mark = np.zeros_like(a.mask)
    if not at:
        mark[caller] = 1
    bank = Settlement(replace(a, mask=mark))
    if at:
        while int(bank.credit[caller]) < at:
            assert not bank.settled
            bank.advance(1, reverse=reverse)
        word = bank.words(caller)
        pos = np.flatnonzero((word & 7) >= 3)[at-1]
        assert ((word[pos:] & 7) >= 3).all()
        bank.mask[caller] |= 1
    pending = 0
    heard = None
    if waits:
        while pending < len(waits) and not bank.settled:
            bank.advance(1, reverse=reverse)
            word = bank.words(responder)
            receipts = np.flatnonzero((word & 7) >= 3)
            if heard is None:
                seen = np.flatnonzero(word[receipts] & 8)
                if len(seen) == 0:
                    continue
                heard = int(seen[0])
            while pending < len(waits) and heard + waits[pending] < len(receipts):
                at = receipts[heard + waits[pending]]
                assert ((word[at:] & 7) >= 3).all()
                bank.mask[responder] |= 2 << pending
                pending += 1
    bank.advance(reverse=reverse)
    assert bank.settled and pending == len(waits)
    return bank


def firsts(bank, active):
    """Record actual incoming credit numbers. Zero means no delivery by settlement."""
    out = []
    for h in active:
        word = bank.words(h)
        incoming = word[(word & 7) >= 3]
        row = []
        for bit in (8, 16, 32, 64, 128):
            present = (incoming & bit) != 0
            row.append(int(present.argmax())+1 if present.any() else 0)
        out.append(row)
    return out


def capture():
    assert VERSION == "level_indexed_repair/0.1"
    for seed, flip in itertools.product((1477, 31091), (False, True)):
        a = prepare(level=3, placement=1, seed=seed, stock=4, reverse_priority=flip)
        yield series(a, seed, flip, itertools.permutations(STATIONS), 384)


def series(a, seed, flip, roles, length):
    active = np.flatnonzero(a.active).tolist()
    assert len(active) == 2550 and set(STATIONS) <= set(active)
    contacts, silence, arms = {}, {}, {}
    for caller, responder, witness in roles:
        if caller not in silence:
            off = experiment(a, caller, responder, False, ())
            other = experiment(a, caller, responder, True, ())
            assert off.fingerprint() == other.fingerprint()
            assert not (off.tape & 240).any()
            silence[caller] = off.fingerprint()
            if not contacts:
                start, base = off.start.copy(), off.tape & 7
                contacts = {h: [a.near[h].tolist(), a.priority[h].tolist(),
                                bytes(off.words(h)[:length] & 7).hex()] for h in active}
            assert np.array_equal(start, off.start) and np.array_equal(base, off.tape & 7)
        bank = experiment(a, caller, responder, False, WAITS)
        replay = experiment(a, caller, responder, True, WAITS)
        assert np.array_equal(start, bank.start) and np.array_equal(base, bank.tape & 7)
        assert bank.fingerprint() == replay.fingerprint()
        arms[f"{caller}/{responder}"] = dict(
            fingerprint=bank.fingerprint(), firsts=firsts(bank, active),
            words={h: bytes(bank.words(h)[:length]).hex() for h in STATIONS},
        )
        print(seed, flip, caller, responder, witness, flush=True)
    return dict(seed=seed, reverse=flip, contacts=contacts, silence=silence, arms=arms)


def save(path, data, record):
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(path.name, sha256(path.read_bytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    save(HERE / "replies.json.gz", list(capture()), bool(sys.argv[1:]))
