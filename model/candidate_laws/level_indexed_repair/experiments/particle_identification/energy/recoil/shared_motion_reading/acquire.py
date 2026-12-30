"""Bid for the same local three outgoing jobs before and after each target payment."""

import ctypes
from copy import deepcopy
from dataclasses import replace
import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
ROUND = HERE.parent / "equal_impulse/round_trip"
F = run_path(str(ROUND / "acquire.py"))
R = run_path(str(ROUND / "read.py"))
W = F["whole"]
from engine import native, FIELDS, View  # noqa: E402


def words(bank, pos, starts=None):
    if starts is None:
        starts = np.zeros_like(bank.credit)
    return {
        u: bank.words(i)[starts[i] :].tobytes().hex()
        for u, i in pos.items()
        if bank.debit[i] + bank.credit[i] > starts[i]
    }


def basket(cut, pos, u, extra=0):
    i = pos[u]
    b = W.reserve(cut, {i: 6})
    if extra:
        W.advance_reserved(b, {i: extra}, limit=0)
    start = b.credit + b.debit
    work = np.array([i], dtype=np.int32)
    view = View(*(getattr(b, k).ctypes.data for k in FIELDS))
    bids = []
    for _ in range(3):
        n = 0
        while True:
            reply = native().mounted(
                ctypes.byref(view),
                b.a.sink,
                b.a.bea,
                b.front.shape[1],
                work.ctypes.data,
                1,
            )
            if reply == 0:
                break
            assert reply == 8
            W.advance_reserved(b, [i], limit=0)
            n += 1
        bids.append(n)
    return [bids, words(b, pos, start)]


def measure(key, original):
    lane, n, mode, clock, priority = key.split("/")
    lane, n, priority = int(lane), int(n), int(priority)
    before, archive_end, pos = F["shoot"](
        lane, n, mode, clock, priority, survey_cuts=True
    )
    (path,) = R["histories"](original, mode, clock)[1]
    target = path["target"]
    assert len(set(path["outer"])) > 1
    a = target[0]
    initial = before.a.stock.copy()
    initial[pos[a]] += 1
    b = W.Settlement(replace(before.a, stock=initial))
    while not b.debit[pos[a]]:
        b.advance(limit=1)
    donors = [pos[u] for u in original["donors"]]
    b = W.reserve(b, donors)
    W.advance_reserved(b, donors, limit=0)
    rows = []
    shot = 0
    stop = F["mount"](lane, n)[-1][1]
    while not b.sent[pos[stop], W.chart(stop).index(a)] and not b.settled:
        old = deepcopy(b)
        b.advance(limit=1)
        if shot + 1 >= len(target):
            continue
        u, v = target[shot : shot + 2]
        door = W.chart(u).index(v)
        if b.sent[pos[u], door] == old.sent[pos[u], door]:
            continue
        inc = words(b, pos, old.credit + old.debit)
        assert (
            int(b.credit[pos[v]] - old.credit[pos[v]]) == 1
            and b.debit[pos[v]] == old.debit[pos[v]]
        )
        rows.append(
            dict(
                edge=[u, v],
                ticket=inc[v],
                old=basket(old, pos, v),
                new=basket(b, pos, v),
            )
        )
        shot += 1
    assert shot == len(target) - 1
    assert {str(u): t for u, t in words(b, pos).items()} == original["pages"]
    stay = target[-1]
    cut = b.debit + b.credit
    b.advance()
    more = words(b, pos, cut)
    controls = [basket(b, pos, stay, e) for e in range(3)]
    # Record only the physical neighbours involved in the basket, at the native
    # slots used by the actual assay, allowing the reader to pair every ticket.
    involved = set(more)
    for row in rows:
        for tag in ("old", "new"):
            involved.update(row[tag][1])
    for _, pages in controls:
        involved.update(pages)
    back = {i: u for u, i in pos.items()}
    roster = {
        u: [[back.get(int(v)) for v in array[pos[u]]] for array in (b.near, b.priority)]
        for u in sorted(involved)
    }
    return dict(rows=rows, after=more, controls=controls), roster


def acquire():
    with gzip.open(ROUND / "books.json.gz") as f:
        original = json.load(f)
    result = {}
    charts = {}
    for mode in ("hit", "local", "preset", "solo"):
        for length in (2, 3):
            for priority in (0, 1):
                key = f"0/{length}/{mode}/long/{priority}"
                result[key], charts[key] = measure(key, original[key])
    return result, charts


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    for name, collection in zip(("books", "doors"), acquire(), strict=True):
        payload = json.dumps(collection, sort_keys=True, separators=(",", ":")).encode()
        dst = HERE / (name + ".json.gz")
        if sys.argv[1:] and not dst.exists():
            with dst.open("xb") as f:
                f.write(gzip.compress(payload, mtime=0))
        assert gzip.decompress(dst.read_bytes()) == payload
    print("Reproduced each target receipt and disposable work comparison.")
