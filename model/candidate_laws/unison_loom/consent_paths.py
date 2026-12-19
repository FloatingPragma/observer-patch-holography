"""Integer checks for the earliest attainable Loom stop after each observed prefix."""

import json

import numpy as np

from . import joint_consent as jc
from .law import HERE


def slots(book, lag):
    """Home numbers followed by the two outputs at each seam, in seam order."""
    for w in range(lag):
        for seam, (a, b) in zip(book.edge, book.pair, strict=True):
            yield w*book.M+seam, a, b


def check_path(book, stock, i, lag, changes):
    """Upper bound by the actual local rule with the listed winners reversed."""
    if not 1 <= lag <= book.T-i or changes != sorted(set(changes)):
        raise ValueError("invalid completion")
    flips = set(changes)
    row = stock[i].tolist()
    for h, (slot, a, b) in enumerate(slots(book, lag), 1):
        win = book.raw[i*book.M+h-1][-1]
        total = row[a]+row[b]
        if slot in flips:
            if total % 2 == 0:
                raise ValueError("ineffective flip")
            win = 1-win
            flips.remove(slot)
        row[a] = (total+win)//2
        row[b] = total-row[a]
        if h % book.M == 0 and ((0 in row and 2 in row) != (h < lag*book.M)):
            raise ValueError("wrong stopping time")
    if flips:
        raise ValueError("unknown contact")


def force_location(book, loads, lag, kind, words):
    """Where must at least one load of this kind remain after any legal repairs?

    Each list of hexadecimal masks gives the successive binary digits of
    nonnegative integer weights per wire. The other kind contributes negatively.
    """
    if kind not in (0, 2):
        raise ValueError("need a discrepancy")
    size = book.n+2*lag*book.M

    def decode(digits):
        bits = [int(word, 16) for word in digits]
        if any(m < 0 or m.bit_length() > size for m in bits):
            raise ValueError("invalid weight bits")
        return [sum(((m >> i) & 1) << j for j, m in enumerate(bits)) for i in range(size)]

    red, blue = map(decode, words)

    def weights(index):
        return (-blue[index], 0, red[index])

    current = [weights(h) for h in range(book.n)]
    values = loads if kind == 2 else [2-v for v in loads]
    start = sum(p[x] for p, x in zip(current, values, strict=True))
    loss = 0
    for slot, a, b in slots(book, lag):
        x, y = current[a], current[b]
        first = book.n+2*slot
        z, w = weights(first), weights(first+1)
        loss += max(x[l]+y[r]-z[m]-w[l+r-m]
                    for l in range(3) for r in range(3)
                    for m in {(l+r)//2, (l+r+1)//2})
        current[a], current[b] = z, w
    if start <= loss:
        raise ValueError("no forced survivor")
    return start, loss, [h for h, row in enumerate(current) if row[2]]


def check_cut(book, stock, i, lag, words):
    """The scarcer kind is positive. Consent requires every one to disappear."""
    loads = stock[i].tolist()
    kind = 2 if loads.count(2) <= loads.count(0) else 0
    start, loss, _ = force_location(book, loads, lag, kind, [[w] for w in words])
    return start, loss


def exact(book, key, opening):
    """Check every lower bound against a signed cut or an attaining path."""
    stock = np.asarray([opening, *book.ends[:-1]])
    lower = jc.deadlines(book, stock)
    spec = json.loads((HERE/"consent_paths.json").read_bytes())[key]
    if len(spec["changes"]) != book.T:
        raise ValueError("missing prefix")
    cuts = dict(spec["cuts"])
    first = lower.copy()
    for i, (lag, flips) in enumerate(spec["changes"]):
        check_path(book, stock, i, lag, flips)
        if i+lag > lower[i]:
            check_cut(book, stock, i, lag-1, cuts.pop(str(i)))
        elif i+lag < lower[i]:
            raise ValueError("earlier than necessary pairing")
        first[i] = i+lag
    if cuts or np.any(np.diff(first) < 0):
        raise ValueError("inconsistent completion times")
    return first
