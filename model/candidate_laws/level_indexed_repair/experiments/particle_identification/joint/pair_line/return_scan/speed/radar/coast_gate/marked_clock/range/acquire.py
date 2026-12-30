"""Make full work purchases on the two original live marked-clock continuations."""

from contextlib import contextmanager
from dataclasses import replace
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace
import ctypes
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "acquire.py"))
BASE = M["BASE"]
H, S, W, V = [M[k] for k in ("H", "S", "W", "V")]
COAST = BASE["RADAR"]["SCIENCE"][3:]
DRV = BASE["DRIVE"]
OLD = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
PI = next(p for p in HERE.parents if p.name == "particle_identification")
with DRV["OPENINGS"]["preparation_imports"]():
    from engine import Settlement, totals


@contextmanager
def intercept(ids):
    fork = BASE["FORK"]
    native = DRV["native"]
    advance = native().advance
    state = {}

    def start(parent):
        b = fork(parent)
        state.update(
            bank=b,
            prior=int(b.credit[ids[W]] + b.debit[ids[W]]),
            start=b.credit + b.debit,
        )
        return b

    def step(*args):
        b = state["bank"]
        if "cut" not in state:
            page = b.words(ids[W])[state["prior"] :]
            if any(
                int(q) % 8 == 3 + list(b.priority[ids[W]]).index(ids[V]) for q in page
            ):
                state["cut"] = fork(b)
                state["word"] = page.tobytes().hex()
        return advance(*args)

    BASE["FORK"] = start
    DRV["native"] = lambda: SimpleNamespace(advance=step)
    try:
        yield state
    finally:
        BASE["FORK"] = fork
        DRV["native"] = native


def prepare(width, sense, src):
    op, ids = BASE["cut"](width, sense, src)
    with intercept(ids) as state:
        panel = M["shot"](op, ids, "clock")
    assert json.loads(json.dumps(panel)) == OLD[f"{sense}/{src}/clock"]
    b = state["cut"]
    start = state["start"]
    names = {i: u for u, i in ids.items()}
    prefix = {
        str(names[i]): b.words(i)[start[i] :].tobytes().hex()
        for i in np.flatnonzero(start != b.credit + b.debit)
    }
    return b, ids, state["word"], prefix


def survey(cut, ids, buyer, dose, motor_date=9):
    b = BASE["FORK"](cut)
    h, s, w = (ids[x] for x in (H, S, W))
    start = b.credit + b.debit
    # At this cut V's acknowledgement has already been retired. Its science
    # is at the next relay. The full upcoming motor turns are unconditional.
    turns = {h: 17 - motor_date, s: 15 - motor_date}
    assert b.stock[h] == 1 + 3 * turns[h] and b.stock[s] - 3 * turns[s] in (1, 2)
    if dose:
        b.stock[ids[buyer]] += dose
    total = int(b.stock.sum())
    sink = b.a.sink
    first_extra = False
    manual = 0
    view = DRV["View"](*(getattr(b, k).ctypes.data for k in DRV["FIELDS"]))
    advance = DRV["native"]().advance
    while turns[h] or turns[s] or not first_extra:
        before = b.debit.copy()
        err = advance(ctypes.byref(view), sink, b.a.bea, b.front.shape[1], 0, 1)
        assert err == 0
        if b.settled:
            break
        for motor in (h, s):
            count = int(b.debit[motor] - before[motor])
            if not count:
                continue
            words = [int(q) % 8 for q in b.words(motor)[-count:]]
            if turns[motor]:
                assert sorted(words) == [0, 1, 2]
                for dest in b.near[motor]:
                    b.stock[dest] -= 1
                    b.stock[sink] += 1
                    manual += 1
                turns[motor] -= 1
            elif motor == s and not first_extra:
                assert b.near[s, words[0]] == w
                b.stock[w] -= 1
                b.stock[sink] += 1
                manual += 1
                first_extra = True
        assert b.stock.min() >= 0 and int(b.stock.sum()) == total
    assert not any(turns.values())
    # Ordinary free service thereafter; cut out silent coordinates using a
    # schedule-independent native upper bound on each paid contact.
    phase = int(b.progress[0] % 2)
    a = replace(b.a, stock=b.stock.copy(), hand=b.hand.copy(), mask=b.mask.copy())
    _, _, bound = totals(a)
    expected = np.flatnonzero(bound.sum(axis=1))
    used = np.unique(np.r_[expected, b.near[bound > 0]])
    active = [used[(used % 2 == lane) & (used != sink)] for lane in (0, 1)]
    size = 2 * (max(map(len, active)) + 1)
    mapping = np.full(len(b.stock), size, np.int32)
    keep = np.concatenate(active)
    for lane, positions in enumerate(active):
        mapping[positions] = 2 * np.arange(1, len(positions) + 1, dtype=np.int32) + lane
    ix = mapping[keep]
    near = np.full((size + 1, 3), size, np.int32)
    near[ix] = mapping[b.near[keep]]
    priority = np.full((size + 1, 3), -1, np.int32)
    inbound = b.priority[keep]
    priority[ix] = np.where(
        (inbound >= 0) & (mapping[inbound] != size), mapping[inbound], -1
    )

    def reduced(field):
        data = np.zeros(size + 1, dtype=field.dtype)
        data[ix] = field[keep]
        return data

    tail = Settlement(
        replace(
            a,
            stock=reduced(b.stock),
            hand=reduced(b.hand),
            mask=reduced(b.mask),
            near=near,
            priority=priority,
            active=reduced(b.a.active),
            sink=size,
            bea=1,
        )
    )
    tail.progress[0] = phase
    tail.advance()
    assert np.array_equal(tail.sent[ix], bound[keep])
    sent = b.sent - cut.sent + bound
    physical_sink = int(sent[b.near == sink].sum())
    assert (
        int(b.stock[sink] - cut.stock[sink]) + int(tail.stock[-1]) - manual
        == physical_sink
    )
    watched = set(ids[u] for u in COAST)
    watched.update(int(j) for i in list(watched) for j in b.near[i] if j != sink)
    indexed = {i: u for u, i in ids.items() if i in watched}
    words = {}
    for i, u in indexed.items():
        head = b.words(i)[start[i] :].tobytes()
        extra = tail.words(mapping[i]).tobytes() if mapping[i] != size else b""
        words[str(u)] = (head + extra).hex()
    leaks = [
        [int(2 * b.a.names[i // 2] + i % 2), int(k), int(sent[i, k])]
        for i, k in zip(*np.where((b.near == sink) & (sent > 0)))
    ]
    return dict(
        words=words,
        leaks=leaks,
        manual=manual,
        extra=first_extra,
        jobs=int(sent.sum()),
        support=int(np.count_nonzero(sent.sum(axis=1))),
    )


def campaign(width, sense=1):
    result = {}
    direct = None
    for src in ("direct", "mirror"):
        cut, ids, word, prefix = prepare(width, sense, src)
        if direct is None:
            direct = (cut.stock.copy(), cut.hand.copy())
        else:
            names = {i: u for u, i in ids.items()}
            result["different_hands"] = [
                int(names[int(i)])
                for i in np.flatnonzero(direct[1][:-1] != cut.hand[:-1])
            ]
            assert np.array_equal(direct[0], cut.stock)
        watched = set(ids[u] for u in COAST)
        watched.update(
            int(j) for i in list(watched) for j in cut.near[i] if j != cut.a.sink
        )
        names = {i: u for u, i in ids.items()}

        def chart(arr, i):
            return [names.get(int(v)) for v in arr[i]]

        charts = {
            names[i]: [chart(cut.near, i), chart(cut.priority, i), int(cut.hand[i])]
            for i in watched
        }
        panel = {"blank": survey(cut, ids, None, 0)}
        for n in (24, 96, 192):
            panel[str(n)] = {str(u): survey(cut, ids, u, n) for u in COAST}
            print(width, sense, src, n, flush=True)
        result[src] = dict(cut_W=word, prefix=prefix, charts=charts, panel=panel)
    return result


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {f"{w}/{sense}": campaign(w, sense) for sense in (1, -1) for w in (8, 9)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
