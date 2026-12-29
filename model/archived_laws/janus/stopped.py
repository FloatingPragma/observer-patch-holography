"""Audit what the two readers can know when they give their answers."""

from hashlib import sha256
import json

from . import law, network


def release(level, seed):
    near = network.levels()[level][0].across.tolist()
    a, b, early = ((19, 0, 3), (79, 3, 9))[level]
    pages, books, _, _ = law.run(level, law.opening(len(near), seed), seed % 3)

    def at(reader, step):
        visible = {}
        for h, (own, received) in books[reader][step].items():
            for author, prefix in zip([h, *near[h]], [own, *received], strict=True):
                first = prefix[0]
                if visible.setdefault(author, first) != first:
                    raise ValueError("two different copies of a first page")
        return tuple(int(visible[h].y > 0) if h in visible else None for h in (a, 1, b))

    # Each choice uses only the corresponding initial book.
    x, _, missing = at(a, 0)
    unseen, u, v = at(b, 0)
    assert missing is None and unseen is None
    y = u ^ v
    early_answer = at(a, early)[1]
    stop = early + x
    chosen = at(a, stop)[1+x]
    assert early_answer == u
    assert (chosen ^ u) == x*y
    for home, arrivals in ((a, (0, early, early+1)), (b, (early+1, 0, 0))):
        for step in range(len(books[home])):
            expected = tuple(bit if step >= first else None
                             for bit, first in zip((x, u, v), arrivals, strict=True))
            assert at(home, step) == expected
        assert at(home, -1) == (x, u, v)
    return bytes((x, u, v, stop)), network.digest(pages, books)


def series(level):
    start = 43840000 + 10000*level
    history, readings = sha256(), sha256()
    counts = [0]*8
    for seed in range(start, start+256):
        row, digest = release(level, seed)
        history.update(bytes.fromhex(digest))
        readings.update(row)
        x, u, v, _ = row
        counts[4*x+2*u+v] += 1
    assert min(counts) > 0
    return dict(level=level, start=start, size=256, counts=counts,
                sha256=history.hexdigest(), readings_sha256=readings.hexdigest())


if __name__ == "__main__":
    print(json.dumps([series(0), series(1)], indent=2))
