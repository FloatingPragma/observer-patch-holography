"""P's held-out phase diagnosis and H's feedback from its own book."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
from dataclasses import replace
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))


def resolved(a, b, ids, limit):
    h = ids[1]
    # Count replies arriving at H after each of H's three-issue groups.
    masks = [3 + list(a.priority[h]).index(v) for v in (ids[6], ids[8])]
    replies = [[], []]
    group = 0
    issued = 0
    for v in b.words(h).tolist():
        if v < 3:
            issued += 1
            if issued % 3 == 0:
                group += 1
                for r in replies:
                    r.append(0)
        elif group and v in masks:
            replies[masks.index(v)][-1] += 1
    assert group == limit
    count = 0
    for i in range(8):
        j = limit - 64 + 15 + 5 * i
        left, right = (sum(r[j : j + 4]) for r in replies)
        assert left in (1, 2) and right in (1, 2)
        count += left == right
    assert count in (0, 4, 8)
    return "1" if count == 4 else "0"


def measure(a, ids, word, reverse):
    b = A["Settlement"](a)
    key = ""
    length = 32 if word else 64
    for i in range(4):
        b.advance(limit=2 * length, reverse=reverse)
        t = length * (i + 1)
        for u, v in (ids[:2], ids[1::-1]):
            k = 3 + list(a.priority[u]).index(v)
            assert b.words(u).tolist().count(k) == t
        decision = word[i] if word else resolved(a, b, ids, t)
        key += decision
        step = {"1": 1, "0": 0, "-": -1}[decision]
        dose = dict(zip(ids[6:], (2 + step, 2 - step, 2 - step, 2 + step), strict=True))
        # Reserve capacity only after the local decision is complete.
        b = A["reserve"](b, dose)
        A["advance_reserved"](b, dose, limit=0)
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    return dict(
        key=key,
        words=[b.words(v).tobytes().hex() for v in ids],
        front=[b.front[i, : b.credit[u]].tolist() for i, u in enumerate(ids[:2])],
    )


def acquire(level, side):
    a, ids = A["setup"](level, side, False, True)
    rows = {}
    for letters in product("01-", repeat=3):
        word = "".join(letters) + "1"
        got = measure(a, ids, word, False)
        assert got == measure(a, ids, word, True)
        rows[word] = got
    # Compare with the fixed, open-loop trials on all eight openings.
    frozen = (HERE / "poles.json.gz").read_bytes()
    (target,) = [
        r
        for r in json.loads(decompress(frozen))
        if r["level"] == level and r["side"] == side
    ]
    assert target["ids"] == ids
    feedback = {}
    for name in ("X+", "X-", "Y+", "Y-", "Z++", "Z+-", "Z-+", "Z--"):
        stock = a.stock.copy()
        stock[ids] = target["rows"][name + "0000"]["stock"]
        lab = replace(a, stock=stock)
        result = measure(lab, ids, "", False)
        assert result == measure(lab, ids, "", True)
        key = result.pop("key")
        control = target["rows"][name + key]
        assert (
            result["words"] == control["words"] and result["front"] == control["front"]
        )
        feedback[name] = key
    return dict(level=level, side=side, rows=rows, feedback=feedback)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    runs = []
    for level, side in product((2, 202), (1, 2)):
        runs.append(acquire(level, side))
        print(level, side, runs[-1]["feedback"], flush=True)
    raw = json.dumps(runs, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "probe.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest(), flush=True)
