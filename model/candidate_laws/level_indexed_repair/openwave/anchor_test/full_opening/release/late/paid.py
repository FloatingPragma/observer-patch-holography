"""Recover the two marks brought to W by receipt 88 from directed ordinals."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "predict.py"))
W = 35
READERS = (0, 11)


def trials():
    """Keep the outcome reader separate. No service cuts enter the calculation."""
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == run_path(str(HERE / "read.py"))["DIGEST"]
    table, rows = json.loads(raw)
    assert len(rows) == 294
    pages = list(map(bytes.fromhex, table))
    for flip, j, a, b, _, prep, release in rows:
        yield (flip, j, a, b), [pages[i] for i in prep], [pages[i] for i in release]
    raw = decompress((HERE / "cross.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "489dd94b47fa98fafa1b84fb2117991c75a465987b780a52628b39f5af46d7cb"
    )
    extra = json.loads(raw)
    assert len(extra) == 12
    for flip, t, a, b, (prep, _, release) in extra:
        key = flip, 2 * (t - 25), a, b
        yield key, list(map(bytes.fromhex, prep)), list(map(bytes.fromhex, release))


def credits(word):
    return sum(x >= 251 for x in word)


def past(flip, words, stop):
    """Least family of local prefixes closed under matching each receipt."""
    ends = [0] * len(words)
    matched = Counter()
    todo = [(W, stop)]
    while todo:
        v, hi = todo.pop()
        lo = ends[v]
        if hi <= lo:
            continue
        ends[v] = hi
        row = P["ORDER"][v]
        for slot, u in enumerate(reversed(row) if flip else row):
            n = words[v].count(251 + slot, lo, hi)
            if not n:
                continue
            # Process this link's receipts in order. The last match includes
            # all earlier ones on the payer's book.
            k = matched[u, v]
            code = P["sent"](u, v)
            for _ in range(n):
                k = words[u].index(code, k) + 1
            matched[u, v] = k
            todo.append((u, k))
    return tuple(w[:n] for w, n in zip(words, ends, strict=True))


def marks(pages, base):
    return tuple(base[u] + credits(pages[u]) for u in READERS)


def witness(flip, pages):
    """Trace one chain reaching the two maximal source prefixes exactly."""
    v = W
    for u in (22, 13, 14, 11, 0):
        n = pages[v].count(P["received"](flip, u, v))
        if u == 0:
            assert n in (104, 105)
        else:
            assert n == {22: 44, 13: 59, 14: 58, 11: 73}[u]
        # Each named outward payment is the last entry of its closed prefix.
        assert P["nth"](pages[u], P["sent"](u, v), n) == len(pages[u])
        v = u
    return n


def check():
    doors, _, _, initial = run_path(str(HERE.parent / "read.py"))["BASE"]["opening"]()
    assert doors[0][1] == 11
    assert tuple(initial[u] for u in READERS) == (101, 99)
    # Find minimum directed hop counts to W, excluding the collection sink.
    near = {W}
    for distance in range(1, 6):
        new = {u for u, row in enumerate(doors) if near.intersection(row)} - near
        assert (0 in new) == (distance == 5)
        assert (11 in new) == (distance == 4)
        near.update(new)

    before, counts = {}, Counter()
    for key, prep, release in trials():
        flip, j, a, b = key
        assert key not in before
        base = [initial[u] + credits(word) for u, word in enumerate(prep)]
        assert (base[0], base[11]) == (104, 100)
        # Hide W's future even from the ordinal search.
        words = release.copy()
        words[W] = words[W][:178]
        assert credits(words[W][:176]) == 87
        assert words[W][175] >= 251 > words[W][176]
        assert words[W][177] == P["received"](flip, 22, W)
        r87 = past(flip, words, 176)
        previous = marks(r87, base)
        assert previous == (319, 316)
        # Entry 177 is an issue. Its only predecessor is the local prefix.
        before[key] = prep, r87, words[W]
        r88 = past(flip, words, 178)
        current = marks(r88, base)
        ordinal = witness(flip, r88)

        # Only the delivered Ada marks enter the forecast. Score afterwards.
        company = int(previous[0] == current[0])
        assert company == P["EARLY"]["S"]["company"](release[W], 89)[-1]
        assert company == int(a == 0) == int(ordinal == 104)
        assert current == ((319, 319) if company else (322, 320))
        counts[ordinal, current, company] += 1

    assert len(before) == 306
    assert counts == {(104, (319, 319), 1): 118, (105, (322, 320), 0): 188}
    # Matched controls include the issue at 177 and W's own contact at 178.
    for flip in (False, True):
        for j in range(25):
            ref = before[flip, j, 0, 0]
            for a, b in ((1, 0), (1, 1), (6, 6)):
                assert before[flip, j, a, b] == ref
    print("0 to 11 ordinal, marks at R88 and company at R89", dict(counts))
    print("Identical predecessor books through entry 177 and W through 178", 150)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
