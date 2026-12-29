"""Read the signs twice, once from each end. Keep the two opening parities separate."""

from collections import Counter
from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import contact, contact_replay, odds, odds_trial


def score(book, peer, *, left, samples=0):
    local = [row.reply.page for row in book if row.reply is not None]
    other = odds_trial.pages(book, peer)
    check(len(local) == len(other) and len(local) in (6, 12))
    a, b = (local, other) if left else (other, local)
    s = a[0].x*b[0].x
    label = 1+sum(p.w for p in b[1:1+samples]) if samples else s
    i = 1+samples
    values = [a[i].w, b[i].w, s*a[i].w*b[i].w]
    visits = (1 if len(local) == 6 else 3) if samples else (2 if len(local) == 6 else 4)
    for t in range(i+1, i+1+2*visits, 2):
        sigma, tau = a[t-1].x, b[t-1].x
        check(a[t].w == sigma and b[t].q == 0)
        beta, w = b[t].w, a[t+1].w
        values.extend((sigma*w, sigma*s*beta*w, sigma*s*tau*w))
        a, b = b, a
    return label, values


def collect(level, arm, *, samples=0, fixed=False):
    start = 18900000+contact.ARMS.index(arm)*1000+level*10000
    if samples:
        start = 18920000+level*10000+samples*1000+5000*fixed
    options = dict(samples=samples, fixed=fixed)
    size = 192 if level else 128
    partners = odds.partners(level)
    counts = Counter()
    sha = sha256()
    for seed in range(start, start+size):
        books = contact.settle(level, seed, seed % 3, arm, **options)
        if seed == start:
            for order in range(3):
                check(books == contact.settle(level, seed, order, arm, **options))
        contact_replay.inspect(level, seed, arm, books, partners, **options)
        sha.update(bytes.fromhex(digest(books)))
        first, last = [{h: v for row in log for h, v in row.new} for log in (books[0], books[-1])]
        check(len(first) == len(books) and first == last)
        for h, j in enumerate(partners):
            if h < j:
                label, values = score(books[h], j, left=True, samples=samples)
                check((label, values) == score(books[j], h, left=False, samples=samples))
                if not samples:
                    check(label == first[h].page.x*first[j].page.x)
                counts.update((label, i, value) for i, value in enumerate(values))

    def totals(s, width):
        return [[counts[s, i, a] for a in (-1, 1)] for i in range(width)]

    width = 15 if level else 9
    if samples:
        groups = {str(m): totals(m, 12 if level else 6)
                  for m in range(1-samples, 2+samples, 2)}
        results = dict(samples=samples, fixed=fixed, groups=groups)
    else:
        results = dict(minus=totals(-1, width), plus=totals(1, width))
    return dict(arm=arm, start=start, size=size, homes=len(partners),
                atlas=network.levels()[level][1].mesh[0]["native_sha256"],
                sha256=sha.hexdigest(), **results)


if __name__ == "__main__":
    print(json.dumps([collect(i, arm) for i in (0, 1) for arm in contact.ARMS], indent=2))
