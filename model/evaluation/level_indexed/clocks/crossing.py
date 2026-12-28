"""A local-history test with two payments for calibration on each link."""
from collections import defaultdict
from itertools import combinations

from .books import decode, layers


def diaries(near, words, sources=(34, 8, 36, 2, 18)):
    """Reconstruct offered pages and the two shared counters on ordinary priority.

    Merge the two registers of each home. Grant the reader even the relative
    order of its simultaneous activity, without a count of the empty layers.
    The grades and the rest of the sphere are used only by the verifier.
    """
    books, source = decode(near, words)
    grade = layers(books, source)
    target = {pay: take for take, pay in source.items()}
    counters = [0]*len(books)
    pages = [[0]*10 for _ in books]
    front = [[0, 0] for _ in books]
    credit = [0]*len(books)
    masks = [0]*len(books)
    for k, i in enumerate(sources):
        masks[i] = 1 << k
    pairs = [a | b for a,b in combinations([1, 2, 4, 8, 16], 2)]
    last, records = {}, defaultdict(list)

    def log(event, offer):
        i, k = event
        assert counters[i] == k
        counters[i] += 1
        home = i//2
        records[home].append((i, last.get(home) == h, words[i][k], offer))
        last[home] = h

    for pay in sorted(grade, key=lambda e: (grade[e], e)):
        h = grade[pay]
        i, k = pay
        assert words[i][k] >> 3 == masks[i]
        log(pay, None)
        if pay not in target:
            continue
        take = target[pay]
        j, _ = take
        log(take, (i, tuple(pages[i]), tuple(front[i])))
        credit[j] += 1
        joined = masks[j] | masks[i]
        if joined != masks[j] and joined in pairs:
            pages[j][pairs.index(joined)] = (credit[j] << 32) + j + 1
        masks[j] = joined
        pages[j] = [old or sent for old, sent in zip(pages[j], pages[i])]
        front[j] = list(map(max, front[i], front[j]))
        if j in (0, 11):
            front[j][int(j == 11)] = credit[j]

    assert counters == list(map(len, books))
    contacts = {}
    for issuer in (15, 31):
        outgoing = [n for n, (i, _, b, _) in enumerate(records[issuer//2], 1)
                    if i == issuer and (b & 7) == near[i].index(28)]
        incoming = [n for n, (i, _, _, offer) in enumerate(records[14], 1)
                    if i == 28 and offer and offer[0] == issuer]
        assert len(outgoing) == len(incoming) >= 3
        dates = [grade[e] for e in sorted(grade)
                 if e[0] == issuer and books[e[0]][e[1]] == (28, 1)]
        contacts[issuer] = outgoing[:3], incoming[:3], dates[:3]
    return records, contacts
