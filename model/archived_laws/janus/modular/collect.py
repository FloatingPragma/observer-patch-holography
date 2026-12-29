"""Exhaust all second requests and both private poles on each terminal request."""

from itertools import product
from pathlib import Path
import json
import sys

from .. import law, network

ROOT = Path(__file__).resolve().parents[1] / "records" / "modular"


def read(seals, contacts):
    # Only delivered, addressed prefixes of home 0. Require all copies to agree.
    found = []
    if 0 in seals:
        found.append(seals[0][0])
    for origin, (_, heard) in seals.items():
        for peer, pages in zip(contacts[origin], heard, strict=True):
            if peer == 0:
                found.append(pages)
    longest = max(found, key=len, default=())
    assert all(row == longest[: len(row)] for row in found)
    return longest


def run(last, first=1):
    if not __debug__ or (first, last) not in ((1, 0), (1, 1), (0, 0), (5, 5), (1, 5)):
        raise ValueError("Use enabled assertions and a registered last request")
    start = list(law.opening(20, 321))
    contacts = network.levels()[0][0].across.tolist()
    words = []
    views = None
    for q, u, v in product(range(12), repeat=3):
        start[0] = (first, ((first, first), (q, u), (last, v)))
        _, books, _, clocks = law.run(0, tuple(start), order=2)
        final = books[19][-1]
        assert len(final) == 20 and all(row[-1] == final for row in books)
        pages = read(final, contacts)
        assert tuple(p.q for p in pages) == (first, q, last)
        assert all(p.w == p.x * p.y and abs(p.x) == abs(p.y) == 1 for p in pages)
        assert all(list(c) == list(range(1, 10)) for c in clocks)
        masks = []
        for log in books:
            row = []
            for seals in log:
                prefix = read(seals, contacts)
                assert pages[: len(prefix)] == prefix
                row.append(len(prefix))
            masks.append(row)
        if views is None:
            views = masks
        assert views == masks
        words.append(
            "".join("+" if s == 1 else "-" for p in pages for s in (p.x, p.y, p.w))
        )
    return dict(
        size=20,
        seed=321,
        order=2,
        author=0,
        first=[first] * 3,
        last=last,
        order_of_inputs="second request, second pole, third pole, 0..11 last fastest",
        columns="x y w in each slot",
        versions=list(range(4, 10)),
        prefix_lengths=views,
        words=words,
    )


if __name__ == "__main__":
    first, last = map(int, sys.argv[1])
    result = run(last, first)
    path = ROOT / f"menu{first}{last}.json"
    if "--save" in sys.argv:
        with path.open("x") as f:
            f.write(json.dumps(result, separators=(",", ":")) + "\n")
    else:
        assert result == json.loads(path.read_text())
    print(first, last, len(result["words"]))
