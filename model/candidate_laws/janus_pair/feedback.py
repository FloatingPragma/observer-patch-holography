"""What does an independent contact see when the relative signs change?"""

from collections import Counter
from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, law, reader


def right(report):
    if report is None:
        return None
    return report.peer, report.right


def project(entry):
    def strip(rows):
        return tuple((i, right(report)) for i, report in rows)

    return entry.tick, right(entry.reply), strip(entry.new), strip(entry.received)


def keys(book, i, j):
    """Identify a comparison by its contents without supplying either count."""
    out = []
    for old, new in zip(book, book[1:]):
        a = right(old.reply)
        b = right(dict(new.received)[j])
        out.append((a, b) if i < j else (b, a))
    return out


def affine(a, b, c):
    (x, u), (y, v), (z, w) = a, b, c
    return x < y < z and u < v < w and (z - x) * (v - u) == (y - x) * (w - u)


def clocks(books, near):
    results = []
    for i, js in enumerate(near):
        for j in js:
            if j < i:
                continue
            left = keys(books[i], i, j)
            right_side = keys(books[j], j, i)
            check(Counter(left) == Counter(right_side))
            targets = (0, 1, len(left) - 1)
            if any(left.count(left[k]) != 1 for k in targets):
                results.append(None)
                continue
            indices = [right_side.index(left[k]) for k in targets]
            a, b, c = [
                (books[i][k + 1].tick, books[j][l + 1].tick)
                for k, l in zip(targets, indices, strict=True)
            ]
            check(affine(a, b, c) and not affine(a, b, (c[0], c[1] + 1)))
            results.append([i, j, list(a), list(b), list(c)])
    return results


def survey():
    near, _, end = audit.shells(1)
    first = near[0][0]
    sha = sha256()
    projection = sha256()
    rows = []
    for seed in range(14189000, 14189008):
        table = []
        for order, places in enumerate(((), (0,), (first,), (0, first))):
            start = law.opening(1, seed, places)
            books = law.settle(1, seed, start, order=order % 3)
            audit.independent(1, seed, start, books)
            sha.update(bytes.fromhex(digest(books)))
            visible = tuple(tuple(map(project, book)) for book in books)
            if not places:
                reference = visible
                marks = clocks(books, near)
                projection.update(bytes.fromhex(digest(visible)))
            check(visible == reference)
            table.append(reader.panels(1, books, reader.sign, range(end + 1)))
        contrasts = 0
        for period in zip(*table, strict=True):
            for f, g, h, k in zip(*period, strict=True):
                check(f - g - h + k == 0)
                contrasts += f != k
        check(contrasts == 2 * (end + 1))
        rows.append(
            dict(
                seed=seed,
                unresolved=marks.count(None),
                checked=len(marks) - marks.count(None),
                example=marks[0],
                different=contrasts,
            )
        )
    return dict(
        atlas=network.levels()[1][1].mesh[0]["native_sha256"],
        neighbour=first,
        sha256=sha.hexdigest(),
        right_sha256=projection.hexdigest(),
        runs=rows,
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
