"""Native continuations of a settled Level 1 bank with two named clock slots."""

from dataclasses import replace

import numpy as np

from ... import Settlement, advance_reserved, prepare, reserve


def registration(base, a, b):
    # Reindex a pair of physical homes as in the official carried-reference test.
    f = np.arange(base.sink + 1, dtype=np.int32)
    names = base.names.copy()
    if a:
        f[[0, 1, a, a + 1]] = [a, a + 1, 0, 1]
        names[0], names[a // 2] = names[a // 2], names[0]
    p = base.priority[f]
    alt = replace(
        base,
        names=names,
        near=f[base.near[f]],
        priority=np.where(p < 0, -1, f[p]),
        active=base.active[f],
        hand=base.hand[f],
        stock=base.stock[f],
        mask=base.mask[f],
        sources=f[base.sources].tolist(),
        bea=int(f[b]),
    )
    assert all(alt.address(int(f[i])) == base.address(i) for i in range(158))
    return alt, f


def clear(parent, grants):
    child = reserve(parent, grants)
    advance_reserved(child, grants)
    assert child.settled and np.all(child.stock[:158] == 1)
    return child


def compact(parent, child, f):
    books = []
    for h in f[:158]:
        n = len(parent.words(h))
        assert np.array_equal(parent.words(h), child.words(h)[:n])
        books.append(child.words(h)[n:].tobytes().hex())
    return books


def reports(parent, child, f, pair, audit=False):
    result = []
    for r, v in enumerate(pair):
        h = int(f[v])
        start = int(parent.credit[h])
        end = int(child.credit[h])
        times = child.front[r, start:end].tolist()
        if audit:
            journal = [x for x in child.journal(h) if x["kind"] == "credit"]
            assert [x["latestForeignCredit"] for x in journal[start:]] == times
        result.append(times)
    return result


def acquire():
    base = prepare(level=1, seed=1477, stock=4, placement=1, reverse_priority=False)
    cold = Settlement(base).advance()
    assert (
        cold.fingerprint()
        == "0bbd0a12e356702b140516fdab211fbdaa819a04e49470f061b447adc34cecdf"
    )
    assert np.all(cold.mask[:158] == 31)
    bank = {
        k: getattr(cold, k).tolist()
        for k in ("sent", "page", "known", "credit", "debit")
    }
    bank.update(near=base.near[:158].tolist(), sink=160, records=[], readers=[])
    for pair in [(0, 7), (98, 105), (96, 103)]:
        mesh, f = registration(base, *pair)
        parent = Settlement(mesh).advance()
        assert all(
            np.array_equal(cold.words(i), parent.words(f[i])) for i in range(158)
        )
        row = dict(
            pair=list(pair), fingerprint=parent.fingerprint(), visits=[], doubles=[]
        )
        for src in range(158):
            child = clear(parent, [int(f[src])])
            assert np.array_equal(child.page, parent.page)
            words = compact(parent, child, f)
            if pair[0] == 0:
                bank["records"].append(
                    dict(src=src, words=words, known=child.known.tolist())
                )
            else:
                assert bank["records"][src]["words"] == words
            row["visits"].append(reports(parent, child, f, pair, src in (42, 82)))
        for src in range(1, 158):
            child = clear(parent, [int(f[0]), int(f[src])])
            row["doubles"].append(reports(parent, child, f, pair, src == 24))
        bank["readers"].append(row)
    return bank
