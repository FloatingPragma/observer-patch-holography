"""Acquire the common calibration and the receiver tests under native repair."""

from __future__ import annotations

import gzip
import json
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from patch_probe import (  # noqa: E402
    FLIGHT,
    Settlement,
    prepare,
    reserve,
    advance_reserved,
    books,
    snapshot,
    common_cut,
)


def encoded(record):
    return json.dumps(record, sort_keys=True, separators=(",", ":")).encode()


def prefix(tape):
    count = 0
    listening = False
    for i, word in enumerate(tape):
        incoming = int(word) % 8 >= 3
        if incoming and not listening:
            count += 1
            if count > 3:
                return tape[:i]
        listening = incoming
    return tape


def ordinary(archive):
    a = prepare(202, placement=1, seed=1499, stock=4, reverse_priority=True)
    b = Settlement(a).advance()
    assert b.settled and b.fingerprint() == archive["cold"]
    return {
        str(i): dict(
            near=a.near[i].tolist(),
            priority=a.priority[i].tolist(),
            name=a.address(i),
            words=prefix(b.words(i)).tobytes().hex(),
        )
        for i in range(a.sink)
        if a.active[i]
    }


def run(opening, start, entry, donor, site, n, watch=None):
    b = reserve(opening, [72, donor])
    reference = extra = None
    while True:
        if reference is None and int(b.credit[72] + b.debit[72]) == entry:
            reference = int(b.credit[72])
            advance_reserved(b, [72], limit=0)
        if extra is None and (site is None or b.credit[site] - start[0][site] >= n):
            extra = [int(b.credit[donor]), int(b.debit[donor])]
            advance_reserved(b, [donor], limit=0)
        if b.settled:
            break
        if watch:
            watch(b, True)
        advance_reserved(b, limit=1 if b.remaining or watch else -1)
        if watch:
            watch(b, False)
    return dict(
        control=[entry, donor, site, n],
        reference=reference,
        extra=extra,
        words={i: item["words"] for i, item in books(b, start).items()},
    )


def collect(more=False):
    archive = json.loads(gzip.decompress(FLIGHT.read_bytes()))
    early = ordinary(archive)
    opening = common_cut(archive)
    start = snapshot(opening)
    donors = [105, 74, 55] if more else [51, 103, 136]
    controls = [(None, 0), *product([0, 49], [1, 2, 3])]
    trials = [
        run(opening, start, entry, donor, *trigger)
        for entry, donor, trigger in product([3483, 3486], donors, controls)
    ]
    sent = {i: start[2][int(i)].tolist() for i in early}
    if more:
        original = json.loads(gzip.decompress((HERE / "trials.json.gz").read_bytes()))
        assert early == original["early"] and sent == original["sent"]
        return trials
    return dict(cold=archive["cold"], early=early, sent=sent, trials=trials)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay.")
    more = "--more" in sys.argv
    raw = encoded(collect(more))
    p = HERE / ("followup.json.gz" if more else "trials.json.gz")
    if "--record" in sys.argv:
        with p.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print(len(raw), sha256(raw).hexdigest())
