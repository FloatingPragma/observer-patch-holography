"""Each buyer uses only its own issues, receipts and delivered partner dates."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))


def shift(w, k):
    return w[k:] + w[:k]


def lag(w, v):
    (answer,) = (k for k in range(8) if shift(w, k) == v)
    return answer


def short_scan(template, total):
    candidates = [shift(template, i) for i in range(8)]
    past = tuple(total(i) for i in range(7))
    (pair,) = [
        (x, y)
        for x, y in combinations_with_replacement(candidates, 2)
        if all(x[i] + y[i] == v for i, v in enumerate(past))
    ]
    x, y = pair
    if x == y:
        return pair

    def signal(a, b, i):
        return a[(i + 2) % 8] + b[i]

    j = next(i for i in range(5) if signal(x, y, i) != signal(y, x, i))
    answer = total(64 + j)
    assert answer in (signal(x, y, j), signal(y, x, j))
    return (x, y) if answer == signal(x, y, j) else (y, x)


def choose(role, book, dates, peer, first, second, start, short):
    """Return two grant splits. No read access to other stations or opening labels."""
    strips = [[], []]
    received = [None]
    issue = 0
    marks = iter(dates)
    for event in book:
        if event < 3:
            issue += 1
            if issue % 3 == 0:
                for s in strips:
                    s.append(0)
        else:
            date = int(next(marks))
            if event == peer:
                received.append(date)
            elif issue:
                index = (first, second).index(event)
                strips[index][-1] += 1
    assert next(marks, None) is None
    assert issue == 3 * (start + 96) and len(received) == 1 + start + 96

    def total(i):
        t = start + 16 + i
        return received[t + 1] - received[t] - 1

    previous = [tuple(s[start + 15 : start + 23]) for s in strips]
    now = [tuple(s[start + 79 : start + 87]) for s in strips]
    assert now[0] == shift(previous[0], 2) and now[1] == previous[1]
    template = previous[0]
    if short:
        first_peer, other_peer = short_scan(template, total)
    else:
        before = tuple(total(i) for i in range(8))
        change = tuple(total(64 + i) - v for i, v in enumerate(before))
        # Compare the delivered change with the eight rotations of a local word.
        pulse = tuple(a - b for a, b in zip(shift(template, 2), template, strict=True))
        k = lag(pulse, change)
        first_peer = shift(template, k)
        other_peer = tuple(n - b for n, b in zip(before, first_peer, strict=True))
        lag(template, other_peer)
    wanted = (first_peer, other_peer) if role == 0 else (other_peer, first_peer)
    doses = []
    for observed, target in zip(now, wanted, strict=True):
        delta = lag(observed, target)
        assert delta % 2 == 0
        outer = (delta // 2 + 2) % 4
        doses.extend([4 - outer, outer])
    return doses


def policy(a, ids, b, role, start, short):
    u = ids[role]
    ports = a.priority[u].tolist()
    lanes = (ids[1 - role], ids[2 + 4 * role], ids[4 + 4 * role])
    slots = [3 + ports.index(v) for v in lanes]
    return choose(role, b.words(u), b.front[role, : b.credit[u]], *slots, start, short)


def release(a, ids, reverse, short=False):
    b = A["Settlement"](a)
    actions = []
    for i in range(4):
        for stage, length in enumerate((64, 32)):
            b.advance(limit=2 * length, reverse=reverse)
            if stage == 0:
                dose = [1, 3, 2, 2] * 2
                for role in range(2):
                    u = ids[role]
                    peer = 3 + a.priority[u].tolist().index(ids[1 - role])
                    assert b.words(u).tolist().count(peer) == 96 * i + 64
            else:
                dose = policy(a, ids, b, 0, 96 * i, short) + policy(
                    a, ids, b, 1, 96 * i, short
                )
            actions.append(dose)
            command = dict(zip(ids[2:], dose, strict=True))
            b = A["reserve"](b, command)
            A["advance_reserved"](b, command, limit=0)
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    return dict(
        actions=actions,
        words=[b.words(v).tobytes().hex() for v in ids],
        front=[b.front[i, : b.credit[u]].tolist() for i, u in enumerate(ids[:2])],
    )


def acquire(level, side, starts):
    a, ids = A["setup"](level, side, False, False)
    assert starts["ids"] == ids
    rows = {}
    for k, row in starts["rows"].items():
        if not k.endswith("0000"):
            continue
        stock = a.stock.copy()
        stock[ids] = row["stock"]
        app = replace(a, stock=stock)
        result = release(app, ids, False)
        assert result == release(app, ids, True)
        assert result == release(app, ids, False, short=True)
        rows[k[:-4]] = result
    return dict(level=level, side=side, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    panels = json.loads(decompress((HERE / "poles.json.gz").read_bytes()))
    result = []
    for lab in panels:
        result.append(acquire(lab["level"], lab["side"], lab))
        print(lab["level"], lab["side"], len(result[-1]["rows"]), flush=True)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "local.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(sha256(raw).hexdigest(), flush=True)
