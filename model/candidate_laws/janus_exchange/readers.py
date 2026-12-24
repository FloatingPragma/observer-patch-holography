"""Recover a forecast from one observer or either of two disjoint groups."""

from collections import Counter
from hashlib import sha256
import json
from math import sqrt

from ..janus import network
from . import audit, law, oblique
from .audit import check

# One observer per closed neighbourhood, verified before use.
PANEL = (0, 6, 9, 15, 19, 23, 25, 31, 34, 39, 43, 46, 51, 53, 59, 63, 67, 69, 74, 78)


def mask(report):
    return report.peer, report.page.x


def visible(h, book):
    """Use no decision, second sign or later delivery than the final question."""
    end = len(book) - 2
    first = {i: mask(a) for entry in book[: end + 1] for i, a in entry.new}
    panels = [first]
    for r in range(1, end):
        panel = {i: mask(a) for i, a in book[r + 1].received}
        panel[h] = mask(book[r].reply)
        panels.append(panel)
    return panels


def rate(a, b, seen):
    """Conditional chance of a transposition, in eighteenths."""
    if a not in seen:
        if b not in seen:
            return 1
        a, b = b, a
    j, x = seen[a]
    if j != b:
        return 0
    if b not in seen:
        return 3
    k, y = seen[b]
    return 18 if k == a and x != y else 0


def forecast(local, near, source):
    """Marginalize the hidden choices without assuming independence of links."""
    row = [int(h == source) for h in range(len(near))]
    for panel in local:
        # Apply the unconditioned kernel everywhere, then replace only
        # conductances incident to visible sites.
        step = [15 * row[h] + sum(row[j] for j in js) for h, js in enumerate(near)]
        for h in panel:
            for j in near[h]:
                if j < h and j in panel:
                    continue
                change = (rate(h, j, panel) - 1) * (row[j] - row[h])
                step[h] += change
                step[j] -= change
        row = step
    check(min(row) >= 0 and sum(row) == 18 ** len(local))
    return row


def owners(near):
    few, many = [], []
    for h, js in enumerate(near):
        group = [h, *js]
        few.append([i for i in group if i in PANEL])
        many.append([i for i in group if i not in PANEL])
        check(len(few[-1]) == 1 and len(many[-1]) == 3)
    return few, many


def vote(values):
    if len(values) == 1:
        return values[0]
    a, b, c = values
    if a == b or a == c:
        return a
    check(b == c)
    return b


def predict(views, groups, bad=None):
    """The pool reads one or three direct copies per author, never the truth."""
    n = len(groups)
    count = len(views[groups[0][0]])

    def read(author, holders, r):
        values = []
        for i in holders:
            j, x = views[i][r][author]
            values.append((j, -x if i == bad else x))
        return vote(values)

    # First pages also travelled farther. Use only a direct copy here.
    return tuple(tuple(read(h, groups[h], r) for h in range(n)) for r in range(count))


def decisions(h, book):
    out = {i: a.page.w for i, a in book[-1].received}
    out[h] = book[-2].reply.page.w
    return out


def loss(stats, label, estimate, denominator, target, negatives):
    """Numerators for the two squared losses. The sign score assumes a reversal."""
    stats[label + "_mass"] += sum(estimate) * denominator
    stats[label + "_square"] += sum(a * a for a in estimate)
    stats[label + "_hit"] += estimate[target] * denominator
    stats[label + "_signed"] += (
        sum(a * (1 - 2 * v) for a, v in zip(estimate, negatives, strict=True))
        * denominator
    )


def trial(books, near, plain, groups, tally):
    few, many = groups
    views = [visible(h, b) for h, b in enumerate(books)]
    small = predict(views, few)
    large = predict(views, many)
    check(small == large)
    for bad in range(len(books)):
        if bad not in PANEL:
            check(predict(views, many, bad) == small)
    end = len(small)
    denominator = 18**end
    target = oblique.position(small, 0)
    displaced = near[target][0]
    own = [forecast(view, near, 0)[h] for h, view in enumerate(views)]
    pooled = [denominator * int(h == target) for h in range(len(books))]
    # Now unseal the final answers. Each group uses its own books only.
    reports = [decisions(h, b) for h, b in enumerate(books)]

    def read(pool):
        return [
            vote([reports[i][h] for i in holders]) for h, holders in enumerate(pool)
        ]

    answers = read(few)
    check(answers == read(many))
    negative = [int(w < 0) for w in answers]
    for h, num in enumerate(own):
        if num in (0, denominator):
            check(num == pooled[h])
            tally["certain_yes" if num else "certain_no"] += 1
        else:
            tally["ambiguous"] += 1
    tally["destination"] += negative[target]
    tally["shifted"] += negative[displaced]
    tally["moved"] += int(target != 0)
    label = "yes" if own[0] == denominator else "no" if not own[0] else "unknown"
    tally[label] += 1
    tally[label + "_return"] += int(target == 0)
    tally[label + "_negative"] += negative[0]
    for name, p in (("plain", plain), ("own", own), ("pooled", pooled)):
        loss(tally, name, p, denominator, target, negative)


def arm(start, source, near, plain, groups):
    initial = [0] * len(near)
    if source:
        initial[0] = network.opp[0]

    def request(h, t):
        return int(t > 0)

    tally = Counter()
    sha = sha256()
    count = 128
    for i in range(count):
        seed = start + i
        books = law.settle(1, seed, initial, request, order=i % 3)
        trial(books, near, plain, groups, tally)
        check(audit.independent(1, seed, initial, request, books) == 11)
        sha.update(bytes.fromhex(audit.digest(books)))
    score = {}
    for name in ("plain", "own", "pooled"):
        square, hit, signed, mass = (
            tally.pop(name + "_" + key) / (count * 18**22)
            for key in ("square", "hit", "signed", "mass")
        )
        # Change of summed squared error for negatives vs predicting the
        # ordinary rate everywhere, g=1/sqrt(5), delta prediction=g*p.
        score[name] = dict(
            location=round(1 + square - 2 * hit, 8),
            excess=round((square - mass) / 5 + signed / sqrt(5), 8),
        )
    return dict(
        seed=start,
        count=count,
        source=source,
        sha256=sha.hexdigest(),
        scores=score,
        **dict(sorted(tally.items()))
    )


def survey():
    screen, bridge, _ = network.levels()[1]
    near = screen.across.tolist()
    groups = owners(near)
    plain = oblique.transport(near, 0, 11)
    return dict(
        atlas=bridge.mesh[0]["native_sha256"],
        runs=[
            arm(start, source, near, plain, groups)
            for start, source in ((14183000, False), (14183200, True))
        ],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
