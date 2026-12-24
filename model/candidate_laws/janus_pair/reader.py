"""Forecast a location from one sign per report, then open the fresh decisions."""

from ..janus_exchange.audit import check
from ..janus_exchange.readers import owners
from .audit import shells


def visible(row):
    return row.peer, row.right.x


def sign(row):
    return row.left.w * row.right.w


def compare(books, groups, read, versions):
    """Use only the books in groups, aligning by the author's count."""

    def value(h, r):
        vals = []
        for i in groups[h]:
            if i == h:
                report = books[i][r].reply
            else:
                report = dict(books[i][r + 1].received)[h]
            vals.append(read(report))
        check(len(set(vals)) == 1)
        return vals[0]

    return [[value(h, r) for h in range(len(groups))] for r in versions]


def panels(level, books, read, versions):
    near, _, _ = shells(level)
    if level == 0:
        return compare(books, [[i] for i in range(len(near))], read, versions)
    few, many = owners(near)
    result = compare(books, few, read, versions)
    check(result == compare(books, many, read, versions))
    return result


def predecessor(choices, h):
    j, x = choices[h]
    k, y = choices[j]
    return j if k == h and x == y else h


def trace(choices, home):
    path = [home]
    for row in choices:
        path.append(predecessor(row, path[-1]))
    return path


def local(book, r, h, enabled):
    """A home sees its own preceding report and a delivered contact."""
    old = book[r - 1].reply
    receipt = dict(book[r].received)[old.peer]
    if enabled and receipt.peer == h and old.right.x == receipt.right.x:
        return sign(receipt)
    return sign(old)


def evaluate(level, books, home, *, enabled=True):
    near, _, end = shells(level)
    choices = panels(level, books, visible, range(end))
    path = trace(choices, home) if enabled else [home] * (end + 1)
    shifted = near[path[-1]][0]
    rows = panels(level, books, sign, range(end + 1))
    errors = 0
    encounters = 0
    for r in range(1, end + 1):
        for h, book in enumerate(books):
            i = predecessor(choices[r - 1], h) if enabled else h
            expected = rows[r - 1][i]
            check(expected == local(book, r, h, enabled))
            errors += int(rows[r][h] != expected)
            j = choices[r - 1][h][0]
            if (
                h < j
                and choices[r - 1][j][0] == h
                and rows[r - 1][h] == rows[r - 1][j] == -1
            ):
                encounters += 1
    negatives = [[h for h, z in enumerate(row) if z < 0] for row in rows]
    return path, shifted, negatives, errors, encounters
