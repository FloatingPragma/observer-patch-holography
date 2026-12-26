"""Read the earlier setting from delivered packets and compare two preparations."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ..janus_exchange.audit import check, digest
from . import joint, law, reversal, reversal_trial


def records(books):
    """Use a single fixed direct reader per source for all later questions."""
    left, right = [{h: v for entry in log for h, v in entry.new} for log in (books[0], books[-1])]
    check(len(left) == len(books) and left == right)
    for h, opening in left.items():
        neighbour, source = books[h][1].received[0]
        check(left[neighbour] == source)
        reader = books[neighbour]
        first = dict(reader[2].received)[h].page
        last = dict(reader[4].received)[h]
        k = joint.TURNS[opening.page.q].index(first.q)
        j = last.page.q
        check(k in (4, 5) and j in (4, 5))
        turned = last.request == law.JOINT
        check(turned or last.request == (j, 1))
        yield k, j, -first.w, last.page.w, turned, source.page.x, opening.page.x


def collect(level, tag):
    old = tag is None
    start = (18100000 if old else 18500000+10000*(tag == "private"))+1000*level
    reuse = tag in ("reused", "public")
    if reuse:
        start = 18600000+1000*level+10000*(tag == "public")
    sha = sha256()
    counts = Counter()
    for seed in range(start, start+120):
        books = reversal.settle(level, seed, seed % 3, probe=False, tagged=tag)
        if seed == start:
            for order in range(3):
                check(books == reversal.settle(level, seed, order, probe=False, tagged=tag))
        reversal_trial.inspect(level, seed, books, False, tagged=tag)
        sha.update(bytes.fromhex(digest(books)))
        for k, j, d, y, turned, mask, own in records(books):
            check(turned == (not old and mask < 0))
            if old:
                i = 4*(d > 0) + 2*(k-4) + j-4
            else:
                label = 4+int(own < 0) if reuse else k
                i = 2*turned + (label != j)
            counts[i, d*y] += 1
    cells = 8 if old else 4
    signs = [[counts[i, a] for a in (-1, 1)] for i in range(cells)]
    check(sum(map(sum, signs)) == 120*len(books))
    if old:
        original = json.loads(Path(__file__).with_name("reference_signs.json").read_text(
            encoding="utf-8"
        ))[level]
        check(original["start"] == start and original["sha256"] == sha.hexdigest())
        check(list(map(sum, zip(*signs))) == original["signs"][2])
    return dict(homes=len(books), start=start, reset=tag,
                sha256=sha.hexdigest(), signs=signs)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse", action="store_true")
    tags = ("reused", "public") if parser.parse_args().reuse else (None, "recorded", "private")
    print(json.dumps([collect(level, tag) for tag in tags
                      for level in (0, 1)], indent=2))
