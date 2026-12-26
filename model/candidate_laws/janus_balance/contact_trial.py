"""Read the signs twice, once from each end. Keep the two opening parities separate."""

from collections import Counter
from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import contact, contact_replay, odds, odds_trial


def score(book, peer, *, left):
    local = [row.reply.page for row in book if row.reply is not None]
    other = odds_trial.pages(book, peer)
    check(len(local) == len(other) and len(local) in (6, 12))
    a, b = (local, other) if left else (other, local)
    s = a[0].x*b[0].x
    values = [a[1].w, b[1].w, s*a[1].w*b[1].w]
    for t in (range(2, 6, 2) if len(local) == 6 else range(2, 10, 2)):
        sigma, tau = a[t-1].x, b[t-1].x
        check(a[t].w == sigma and b[t].q == 0)
        beta, w = b[t].w, a[t+1].w
        values.extend((sigma*w, sigma*s*beta*w, sigma*s*tau*w))
        a, b = b, a
    return s, values


def collect(level, arm):
    start = 18900000+contact.ARMS.index(arm)*1000+level*10000
    size = 192 if level else 128
    partners = odds.partners(level)
    counts = Counter()
    sha = sha256()
    for seed in range(start, start+size):
        books = contact.settle(level, seed, seed % 3, arm)
        if seed == start:
            for order in range(3):
                check(books == contact.settle(level, seed, order, arm))
        contact_replay.inspect(level, seed, arm, books, partners)
        sha.update(bytes.fromhex(digest(books)))
        first, last = [{h: v for row in log for h, v in row.new} for log in (books[0], books[-1])]
        check(len(first) == len(books) and first == last)
        for h, j in enumerate(partners):
            if h < j:
                s, values = score(books[h], j, left=True)
                check((s, values) == score(books[j], h, left=False))
                check(s == first[h].page.x*first[j].page.x)
                counts.update((s, i, value) for i, value in enumerate(values))

    def totals(s):
        return [[counts[s, i, a] for a in (-1, 1)] for i in range(15 if level else 9)]

    return dict(arm=arm, start=start, size=size, homes=len(partners),
                atlas=network.levels()[level][1].mesh[0]["native_sha256"],
                sha256=sha.hexdigest(), minus=totals(-1), plus=totals(1))


if __name__ == "__main__":
    print(json.dumps([collect(i, arm) for i in (0, 1) for arm in contact.ARMS], indent=2))
