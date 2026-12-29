"""Collect replies at the service peer. Reveal the opening only to the scorer."""

from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, law


def report(books, h, r):
    sent = books[h][r].reply
    read = dict(books[sent.peer][r + 1].received)[h]
    check(sent == read)
    return read.page


def read(books, double):
    final = 2 + int(double)
    answers = [
        ([report(books, h, i).w for i in range(1, final)], report(books, h, final))
        for h in range(len(books))
    ]
    labels = {j: msg.page for entry in books[0] for j, msg in entry.new}
    check(len(labels) == len(books))
    for h, (signs, page) in enumerate(answers):
        first = labels[h]
        p = network.pole(first.q, first.w)
        aligned = page.q in (p, network.opp[p])
        yield "".join("+" if w == 1 else "-" for w in signs), aligned, network.side(
            p, page.q
        ) * page.w


def old_headers(books, double):
    """Reconstruct only the leaking request flag and its delivered copies.
    The optimization used the identical sharp switch and private ticket.
    """
    r = 2 + int(double)

    def header(book):
        first = book[0].reply.page
        last = book[r - 1].reply.page
        if network.pole(first.q, first.w) == network.pole(last.q, last.w):
            reply = book[r].reply
            return reply._replace(request=(reply.page.q, 1))
        return book[r].reply

    originals = list(map(header, books))

    def fix(h, book):
        rows = list(book)
        rows[r] = rows[r]._replace(reply=originals[h])
        rows[r + 1] = rows[r + 1]._replace(
            received=tuple((j, originals[j]) for j, _ in rows[r + 1].received)
        )
        return tuple(rows)

    return tuple(fix(i, b) for i, b in enumerate(books))


def arm(double, n=512, *, correct=False, prior=None):
    first = 14224000 if correct else (14222000 if double else 14220000)
    sha = sha256()
    rows = {}
    old = sha256()
    for seed in range(first, first + n):
        books = law.settle(0, seed, double, seed % 3, correct=correct)
        audit.replay(0, seed, double, books, correct=correct)
        sha.update(bytes.fromhex(digest(books)))
        if prior is not None:
            check(not correct)
            old.update(bytes.fromhex(digest(old_headers(books, double))))
        for key, aligned, value in read(books, double):
            row = rows.setdefault(
                key, dict(aligned=0, correct=0, oblique=0, total_sign=0)
            )
            if aligned:
                row["aligned"] += 1
                row["correct"] += int(value == 1)
            else:
                row["oblique"] += 1
                row["total_sign"] += int(value)
    check(sum(v["aligned"] + v["oblique"] for v in rows.values()) == 20 * n)
    if prior is not None:
        check(old.hexdigest() == prior)
    return dict(first=first, books=n, sha256=sha.hexdigest(), answers=rows)


def survey():
    return dict(
        atlas=network.levels()[0][1].mesh[0]["native_sha256"],
        once=arm(False),
        twice=arm(True),
        corrected=arm(True, correct=True),
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2, sort_keys=True))
