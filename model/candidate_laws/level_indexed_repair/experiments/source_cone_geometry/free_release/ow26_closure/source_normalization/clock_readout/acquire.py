"""Ask the rim for six local readings, then check a separate caller's 17 releases."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))["SHELL"]
CHART = LAB["RIG"]["chart"]
TARGET = HERE / "sealed.json.gz"


def instruments(rig, read_slots=None):
    if read_slots is None:
        read_slots = LAB["RIG"]["roster"]
    from continuation import reserve, advance_reserved

    mesh, loc = rig["mesh"], rig["loc"]
    rim = rig["groups"][-1]
    region = set(sum(rig["groups"], []))

    def who(i):
        return int(2 * mesh.names[i // 2] + i % 2)

    def find(short):
        (result,) = [u for u in rim if str(u).endswith(short)]
        return result

    visitor = find("788144")
    readers = {
        0: [find("788032"), 124],
        1: [find("788032"), 102],
        15: [find("788146"), 48],
    }
    roster = {}

    def name(u):
        if str(u) not in roster:
            roster[str(u)] = read_slots(mesh, u)
        return str(u)

    def book(before, after):
        old = before.credit + before.debit
        done = after.credit + after.debit
        assert after.settled and before.stock[mesh.sink] == after.stock[mesh.sink]
        return {
            name(who(int(k))): after.words(k)[int(old[k]) : int(done[k])]
            .tobytes()
            .hex()
            for k in np.flatnonzero(done > old)
        }

    def seal(start, bank, watch):
        # A closing receipt on a separate copy. No recipient can respond
        # between these marks because all markers occupy the same lane.
        lamps = {
            min(v for v in CHART(u) if v not in region and mesh.active[loc(v)])
            for u in watch
        }
        assert len({loc(u) % 2 for u in lamps}) == 1
        paid = [loc(u) for u in sorted(lamps) for _ in range(4)]
        copy = reserve(bank, paid)
        assert not np.any(copy.mask & 16)
        copy.mask[[loc(u) for u in lamps]] |= 16
        advance_reserved(copy, paid, limit=0)
        count = bank.credit + bank.debit
        while (count == copy.credit + copy.debit).all():
            copy.advance(limit=1)

        def notes(u, initial):
            k = loc(u)
            return (
                copy.words(k)[int(initial.credit[k] + initial.debit[k]) :]
                .tobytes()
                .hex()
            )

        return dict(
            lamps={name(u): notes(u, bank) for u in lamps},
            words={name(u): notes(u, start) for u in watch},
        )

    return visitor, readers, book, seal, roster


def capture(width, launches=17, read_slots=None):
    rig = LAB["prepare"](width)
    visitor, readers, book, seal, roster = instruments(rig, read_slots)
    panel = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    out = {}
    for key, original in panel["cases"].items():
        donors = len(bytes.fromhex(original["formation"].get("2", "")))
        occupied = [u for u, bid in original["source"] if len(bid) == 1]
        direct = [u for u in occupied if str(u) not in original["formation"]]
        start, made = rig["source_bank"]([2] * donors + direct)
        assert made == original["formation"]
        pulse = rig["fund"](start, [2, 2, 2])
        assert book(start, pulse) == original["pulse"]
        panelread = {}
        bank = pulse
        for n in range(16):
            if n:
                bank = rig["fund"](bank, [124])
            if n in readers:
                panelread[str(n)] = seal(start, bank, readers[n])
        bank = pulse
        shots = []
        for _ in range(launches):
            nxt = rig["fund"](bank, [visitor])
            shots.append(dict(books=book(bank, nxt), close=seal(bank, nxt, [visitor])))
            bank = nxt
        out[key] = dict(readings=panelread, shots=shots)
    return dict(roster=roster, visitor=visitor, cases=out)


def acquire():
    data = capture(10)
    assert data == capture(14)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    if not TARGET.exists():
        with TARGET.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(TARGET.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Run python -IB acquire.py with assertions.")
    acquire()
