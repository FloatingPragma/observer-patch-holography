"""A grant at one local entry can have several native realizations."""

from gzip import compress, decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "pair" / "acquire.py"))
OP, L = A["OP"], A["L"]
reserve, admit = OP["reserve"], OP["advance_reserved"]
ARCHIVE = HERE / "silent.json.gz"


def size(b):
    return int(b.debit[0] + b.credit[0])


def fields(b):
    assert not any(b.mask) and not any(b.ack) and not any(b.page[0])
    return [b.first.tolist(), b.direct.tolist(), b.known[0].tolist()]


def prior(b):
    return (
        b.words(0).tobytes(),
        b.front[0, : b.credit[0]].tobytes(),
        fields(b),
        [(n, v) for (u, n), v in b.funding_log.items() if u == 0],
    )


def run(base, reverse, plan):
    """Each grant records (new entries, silent half-visits, amount)."""
    b = reserve(base, {0: sum(n for _, _, n in plan)})
    start = size(base)
    ends = []
    snapshots = []

    def step():
        assert not b.settled
        before = size(b)
        b.advance(limit=1, reverse=reverse)
        if size(b) != before:
            ends.append(size(b) - start)
            snapshots.append(fields(b))

    for cut, wait, amount in plan:
        while size(b) < start + cut:
            step()
        assert size(b) == start + cut
        for _ in range(wait):
            if b.settled:
                return None
            step()
            if size(b) != start + cut:
                return None
        admit(b, {0: amount}, limit=0)
        assert b.funding_log[0, size(b)] == (amount,)
    while not b.settled:
        step()
    assert not b.remaining
    word = b.words(0)[start:].tolist()
    marks = b.front[0, base.credit[0] : b.credit[0]].tolist()
    return dict(
        plan=plan,
        ends=ends,
        word=word,
        marks=marks,
        fields=fields(b),
        snapshots=snapshots,
    )


def coupled(base, reverse, label, path=()):
    """Choose one possible wait at the second grant, before any third decision."""
    left = 3 - sum(n for _, _, n in path)
    if path:
        test = run(base, reverse, path)
        assert test is not None
        yield test
        cuts = [j for j in test["ends"] if j > path[-1][0]]
    else:
        cuts = [0]
    for cut in cuts:
        wait = 0
        if len(path) == 1:
            first = path[0][2]
            if (label == 0 and cut == first) or (label == 2 and (first, cut) == (2, 4)):
                wait = 2
        for n in range(1, left + 1):
            yield from coupled(base, reverse, label, (*path, (cut, wait, n)))


def joint(base, reverse, label):
    tests = []
    for d, e in product(range(3 if label == 0 else 2), range(5 if label == 0 else 2)):
        t = run(base, reverse, ((0, 0, 1), (1, d, 1), (4, e, 1)))
        if t is not None:
            tests.append(t)
    return dict(
        label=label,
        tests=tests,
        single=run(base, reverse, ((0, 0, 4),)),
        policies=list(coupled(base, reverse, label)) if label in (0, 2) else [],
    )


def extra(base, reverse, detour):
    tests = []
    for d in range(3 if detour else 1):
        e = 0
        while True:
            t = run(base, reverse, ((0, 0, 2), (2, d, 1), (7, e, 3)))
            if t is None:
                break
            tests.append(t)
            e += 1
    return tests


def acquire(row, reverse):
    key = row["key"]
    ids, opening = OP["setup"](202, row["reverse"], 1478)
    assert opening.bea == 5 and ids == row["ids"]
    warm, dates = OP["release"](opening, ids, OP["PULSES"][key], reverse)
    assert (
        dates == row["at"]
        and [warm.words(u).tobytes().hex() for u in ids] == row["words"]
    )
    pairs = A["SITES"]
    if key != "A":
        due = {0: L["WARM"][key]}
        warm = reserve(warm, due)
        admit(warm, due, reverse=reverse)
        pairs = ((8,), (10,))
    assert warm.settled and size(warm) == {"A": 87706, "B": 87718, "C": 87730}[key]
    out = []
    for label, sites in enumerate(pairs):
        b = reserve(warm, sites)
        admit(b, sites, reverse=reverse)
        assert b.settled and prior(b) == prior(warm)
        if key == "A":
            out.append(joint(b, reverse, label))
        else:
            out.append(extra(b, reverse, (key == "B") == (sites == (8,))))
    return out


def main():
    rows = json.loads(decompress(L["PATH"].read_bytes()))
    data = {}
    for row in rows:
        key = row["key"] + str(int(row["reverse"]))
        data[key] = acquire(row, False)
        assert data[key] == acquire(row, True)
        print(key, "both traversals agree", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with ARCHIVE.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(ARCHIVE.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    main()
