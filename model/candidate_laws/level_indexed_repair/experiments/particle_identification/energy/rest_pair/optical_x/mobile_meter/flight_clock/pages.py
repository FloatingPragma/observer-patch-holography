"""Read the actual pair pages on the first reply. No controller acts on a release."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "far.py"))
A, T, U, GUIDE, ROSTER = (F[k] for k in ("A", "T", "U", "GUIDE", "ROSTER"))
Y = GUIDE[-2]


def read_pages(lab, u):
    row = lab.b.page[lab.ids[u]]
    return [[lab.names[(int(w) & 0xffffffff)-1], int(w) >> 32] if w else None
            for w in row]


def release(parent, turns, mode, reverse, test):
    lab = F["arm"](parent, turns, 0, mode)
    b = lab.b
    assert not b.mask.any() and not b.page.any()
    if test:
        lab.funds(F["D"], 3)
    if mode == "flip":
        i = lab.ids[T]
        b.priority[i] = b.priority[i, ::-1].copy()
    if mode != "plain":
        b.mask[lab.ids[T]] = 1
        b.mask[lab.ids[GUIDE[2]]] = 2
        if mode != "erase":
            b.mask[lab.ids[33360919]] = 4
    old = b.credit + b.debit
    sink = int(b.stock[-1])
    start = {str(u): int(b.credit[lab.ids[u]]) for u in ROSTER}
    # Pause only to copy the two records. No opening changes at the cut.
    reply = None
    i = lab.ids[U]
    n = int(old[i])
    while not b.settled:
        A["settle"](lab, reverse, limit=1)
        w = b.words(i)
        if any(int(op) % 8 == 5 for op in w[n:]):
            reply = {str(u): [lab.pages(old)[str(u)], read_pages(lab, u)] for u in (T, U)}
            break
        n = len(w)
    assert reply is not None
    A["settle"](lab, reverse)
    assert b.stock[-1] == sink
    books = lab.pages(old)
    assert set(map(int, books)) <= ROSTER
    return dict(start=start, reply=reply, books=books)


def guide(parent, extra, last):
    lab, setup = F["panel"](parent, 2, extra)
    if last:
        before = lab.b.credit + lab.b.debit
        commands = []
        lab.face(Y, 32674305, commands)
        lab.face(32674305, Y, commands)
        setup.update(last=commands, records=lab.pages(before),
                     opening=lab.price_state(sorted(ROSTER)))
    return lab, setup


def collect(width, sense, test):
    controls = ("flip",) if test else ("erase",)
    parent, ref = F["rig"](width, sense)
    trials = {}
    for extra in (0, 1):
        for last in (0, 1):
            lab, setup = guide(parent, extra, last)
            rows = {}
            for turns in range(3):
                rows[str(turns)] = {m: release(lab, turns, m, width == 9, test)
                                    for m in ("plain", "vacant", "refill", "marked", *controls)}
            trials[f"{extra}/{last}"] = dict(setup=setup, trials=rows)
    ref["panels"] = trials
    return ref


def main():
    data = {}
    test = "--test" in sys.argv
    for sense in (1, -1):
        for width in (9, 10):
            row = collect(width, sense, test)
            assert data.setdefault(str(sense), row) == row
            print(sense, width, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("second.json.gz" if test else "pages.json.gz")
    if "--record" in sys.argv and not file.exists():
        with file.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--test"}:
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
