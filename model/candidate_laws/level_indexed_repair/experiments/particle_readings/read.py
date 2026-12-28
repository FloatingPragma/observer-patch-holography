"""Recover isolated transfers from Ada and Bea's ordinary paid journals."""

from collections import Counter
from itertools import takewhile
import json
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from engine import Settlement, prepare  # noqa: E402
import reference  # noqa: E402


def key(event):
    sender, side, ordinal = event["contact"]
    return (*sender, side, ordinal)


def read(level, stock=4, mute=False):
    a = prepare(level, stock=stock, mute_fifth=mute)
    b = Settlement(a).advance()
    if level == 1:
        for name, value in reference.run(a).items():
            assert np.array_equal(getattr(b, name), value), name
    books = []
    for h, cut in zip((0, a.bea), b.direct[2:4], strict=True):
        # Use only the named book and only through the actual confirmed
        # receipt. Drop all debits after that last receipt, even at equal credit.
        row = list(takewhile(lambda e: e["clock"]["credit"] <= cut, b.journal(h)))
        while row[-1]["kind"] == "debit":
            row.pop()
        assert row[-1]["clock"]["credit"] == cut
        books.append(row)
    return books


def summarize(books):
    links = {}
    contacts = {}
    observers = []
    for book, other in (books, books[::-1]):
        q = book[0]["stock"] - 1
        stamps = []
        peer = other[0]["owner"]
        for j, e in enumerate(book[1:], 1):
            k = key(e)
            contacts.setdefault(k, []).append(e)
            if e["kind"] == "debit":
                q -= 1
                assert q >= 0
                continue
            if e["peer"] == peer:
                stamps.append(e["clock"]["credit"])
            if q == 0 and j + 1 < len(book) and book[j + 1]["kind"] == "debit":
                links[k] = key(book[j + 1])
            q += 1
        observers.append(
            dict(
                owner=book[0]["owner"],
                confirmedThrough=book[-1]["clock"]["credit"],
                directFirstThree=stamps[:3],
                firstGapOtherThanThree=next(
                    ([i, j] for i, j in zip(stamps, stamps[1:]) if j - i != 3), None
                ),
            )
        )
    # A link refers to exactly one locally available unit at this receiver.
    # Join links only on an actual cross-book contact.
    for entries in contacts.values():
        if len(entries) == 2:
            send, receive = sorted(entries, key=lambda e: e["kind"], reverse=True)
            assert (send["kind"], receive["kind"]) == ("debit", "credit")
            assert (send["owner"], send["peer"]) == (receive["peer"], receive["owner"])
            assert send["packetLabels"] == receive["packetLabels"]
    paths = []
    for start in sorted(set(links) - set(links.values())):
        chain = [start]
        while chain[-1] in links:
            chain.append(links[chain[-1]])
        paths.append(chain)
    assert sum(len(p) - 1 for p in paths) == len(links)
    return dict(
        readers=observers,
        chainsByNumberOfContacts=dict(sorted(Counter(map(len, paths)).items())),
    ), paths


def window(book, lo, hi):
    q = book[0]["stock"] - 1
    records = []
    for e in book[1:]:
        q += 1 if e["kind"] == "credit" else -1
        j = e["clock"]["credit"]
        if lo <= j <= hi:
            records.append(
                dict(
                    version=e["version"],
                    credit=j,
                    kind=e["kind"],
                    peer=e["peer"],
                    contact=e["contact"],
                    mask=e["packetLabels"],
                    surplusAfter=q,
                    latestForeign=e.get("latestForeignCredit"),
                )
            )
    return records


def main():
    books = read(1)
    info, paths = summarize(books)
    ada = window(books[0], 503, 506)
    bea = window(books[1], 510, 510)
    assert [e["surplusAfter"] for e in ada] == [1, 2, 1, 0, 1, 0, 1, 0]
    assert [e["surplusAfter"] for e in bea] == [1, 0]
    assert [key(e) for e in ada[4:]] in paths
    assert [key(e) for e in bea] == [key(e) for e in ada[5:7]]
    assert len({e["mask"] for e in ada + bea}) == 1
    muted = read(1, mute=True)
    assert summarize(muted) == (info, paths)
    for book, control in zip(books, muted, strict=True):
        for x, y in zip(book, control, strict=True):
            for field in ("kind", "contact", "clock", "gateway", "latestForeignCredit"):
                assert x.get(field) == y.get(field)
    assert window(muted[0], 505, 505)[0]["mask"] != ada[4]["mask"]
    output = dict(
        law="level_indexed_repair/0.1",
        placement=1,
        handSeed=1477,
        wholeLevel1=info,
        ada=ada,
        bea=bea,
        mutedFifthWindow=window(muted[0], 505, 506),
        level1TwoUnitGrant=summarize(read(1, stock=2))[0],
        wholeLevel4=summarize(read(4))[0],
    )
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep checks enabled")
    main()
