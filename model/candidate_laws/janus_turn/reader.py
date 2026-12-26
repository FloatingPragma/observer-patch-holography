"""Mask the prior comparison and use only fresh first replies on the three contacts."""

from math import fsum, log1p, prod, sqrt

from ..janus import network
from .law import orientation

ETA = sqrt(5)/72
MAJORITY = (3*ETA - ETA**3)/2


def signed(code):
    # The four low-bit patterns with w = x*y in the Collider encoding.
    if type(code) is not int or not 0 <= code < 96 or code & 7 not in (1, 2, 4, 7):
        raise ValueError("Invalid signed page")
    return network.pole(code >> 3, 1 if code & 4 else -1)


def validate(data, level=None):
    """Audit the whole delivery separately from the masked comparison."""
    near, books = data["near"], data["books"]
    n = len(near)
    if level is None:
        level = {20: 0, 80: 1}.get(n)
    if level not in (0, 1) or near != network.levels()[level][0].across.tolist():
        raise ValueError("Wrong screen or contact order")
    if len(books) != n or not books[0] or any(len(b) != len(books[0]) for b in books):
        raise ValueError("Incomplete books")

    seen = [set() for _ in near]
    end = len(books[0])-1
    for r in range(end+1):
        for h, book in enumerate(books):
            word, heard, added = book[r]
            final = len(seen[h]) == n
            if (r == end) != final or (word is None) != final:
                raise ValueError("Expected one final receipt immediately after coverage")
            if not final:
                if (len(word) != (7 if r else 4) or type(word[0]) is not int
                        or word[0] not in ((-1, 1) if r else (0,))):
                    raise ValueError("Invalid opening or route")
                for page in word[1:]:
                    signed(page)

            # Only the previous neighbours' announcements can supply fresh
            # openings. Check the content and the entry of first appearance.
            prior = [books[j][r-1] for j in near[h]] if r else []
            if heard != [entry[0] for entry in prior]:
                raise ValueError("Missing or altered receipt")
            fresh = {j for _, _, batch in prior for j, _ in batch} - seen[h] if r else {h}
            if not fresh and not final:
                raise ValueError("No growth before coverage")
            if added != [[j, books[j][0][0]] for j in sorted(fresh)]:
                raise ValueError("Incorrect opening delivery")
            seen[h].update(fresh)


def dot(a, b):
    return network.side(a, b) * (1 if b in (a, network.opp[a]) else 1/sqrt(5))


def panel(near):
    chosen = []
    for h, row in enumerate(near):
        if not any(j in chosen for j in row):
            chosen.append(h)
    return chosen


def inputs(near, h, receipts):
    """The three active signals that actually arrived in the selected book."""
    for j, word in zip(near[h], receipts, strict=True):
        k = near[j].index(h)
        pos = k+1 if word[0] == 0 else 2+2*((k+word[0]) % 3)
        yield signed(word[pos])


def first_pages(near, books, h, r):
    """Extract by service contact from the partners' copies. Remove all tags."""
    for k, peer in enumerate(near[h]):
        copy = books[peer][r+1][1][near[peer].index(h)]
        if copy != books[h][r][0]:
            raise ValueError("Service partners disagree")
        yield signed(copy[1+2*((k-copy[0]) % 3)])


def evidence(incoming, responses):
    """Two signed triples in contact order. There is no author or route label."""
    right, left = (prod((1+dot(incoming[(k-delta) % 3], a))/2
                        for k, a in enumerate(responses))
                   for delta in (1, -1))
    if not right + left:
        raise ValueError("Both routes impossible")
    return (right-left)/(right+left)


def counts(data, *, level=None):
    validate(data, level)
    near, books = data["near"], data["books"]
    chosen = set(panel(near))
    end = len(books[0])-1
    scores = {r: [] for r in range(2, end, 2)}
    total, count = 0, 0
    for h, book in enumerate(books):
        for r in range(1, end):
            word, heard, _ = book[r]
            signals = list(inputs(near, h, heard))
            for i, p in enumerate(signals):
                a, b = word[1+2*i:3+2*i]
                total += orientation(signed(b), signed(a), p) or (1 if b & 2 else -1)
                count += 1
            if h in chosen and r in scores:
                replies = tuple(first_pages(near, books, h, r))
                scores[r].append(evidence(signals, replies))
    return count, total, scores


def log_scores(values):
    return [fsum(log1p(sign * MAJORITY * x) for x in values) for sign in (-1, 1)]
