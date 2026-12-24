"""Collect the actual Janus replies before evaluating any geometric response."""

import json
from itertools import product
from pathlib import Path
import sys

from .. import law, network

ROOT = Path(__file__).resolve().parents[1] / "records" / "survey"
SETTINGS = ("00", "01", "10", "11")
ARMS = ("11", "12", "21", "22")


def delivered(seals):
    # Recover addressed replies either from original seals or from a delivered prefix.
    contacts = network.levels()[0][0].across
    seen = {}

    def add(author, prefix):
        if author in (0, 1):
            for k, p in enumerate(prefix[:2]):
                assert seen.setdefault((author, k), p) == p

    for h, (own, heard) in seals.items():
        add(h, own)
        for j, prefix in zip(contacts[h], heard, strict=True):
            add(int(j), prefix)
    return [seen.get(key) for key in ((0, 0), (1, 0), (0, 1), (1, 1))]


def run(setting):
    if not __debug__ or setting not in SETTINGS:
        raise ValueError("Use enabled assertions and a registered setting.")
    start = list(law.opening(20, 321))
    q, r = map(int, setting)
    masks = {}
    words = []
    for arm, f, g, u, v in product(ARMS, (1, 2), (1, 2), range(12), range(12)):
        start[0] = (int(arm[0]), ((1, f), (q, u), start[0][1][2]))
        start[1] = (int(arm[1]), ((1, g), (r, v), start[1][1][2]))
        _, books, _, clocks = law.run(0, tuple(start), order=2)
        assert all(list(c) == list(range(1, 10)) for c in clocks)
        final = books[19][-1]
        assert len(final) == 20 and all(row[-1] == final for row in books)
        pages = delivered(final)
        assert tuple(p.q for p in pages) == (1, 1, q, r)
        assert all(p.w == p.x * p.y and abs(p.x) == abs(p.y) == 1 for p in pages)
        for h, first in ((4, 5), (12, 6), (19, 9)):
            for version in range(first, 10):
                items = delivered(books[h][version - 4])
                mask = "".join(s for s, p in zip("ABUV", items, strict=True) if p)
                assert masks.setdefault(f"{h}.{version}", mask) == mask
                assert all(
                    a is None or a == b for a, b in zip(items, pages, strict=True)
                )
        words.append(
            "".join("+" if a == 1 else "-" for p in pages for a in (p.x, p.y, p.w))
        )
    return dict(
        setting=setting,
        seed=321,
        homes=20,
        order=2,
        words=words,
        ordering="11,12,21,22 openings then first poles 1..2 twice then second poles 0..11 twice, last varies fastest",
        columns="A B U V as xyw, requests 1,1 then setting",
        masks=masks,
    )


if __name__ == "__main__":
    data = run(sys.argv[1])
    path = ROOT / (data["setting"] + ".json")
    if "--save" in sys.argv:
        with path.open("x") as f:
            f.write(json.dumps(data, separators=(",", ":")) + "\n")
    else:
        assert json.loads(path.read_text()) == data
    print(data["setting"], len(data["words"]), data["masks"])
