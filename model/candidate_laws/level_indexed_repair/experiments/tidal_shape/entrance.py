"""A support-only test of the entropy left after reading every local entry from outside."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).with_name("overlaps.py")))
# Number j = 2 mask + indicator(donor 3). J is read before the extra payment.
WITNESSES = (0, 2, 13, 10, 14)
PIVOTS = (3, 8, 9, 1, 2)
SILENT = (0, 7, 18, 19)


def reports(group, sites, payment):
    answers = {}
    channels = []
    for u in group:
        word = payment.get(u, b"")
        received = word[::2].translate(R["SLOT"])
        assert 255 not in received
        order = sites[u]["priority"]
        entries = bytes(i for i in received if order[i] not in group)
        if entries:
            channels.append((u, entries))
        if received:
            answers[u] = received
    return tuple(channels), tuple(answers.items())


def check():
    groups, books = R["collect"]()
    starts = sorted(set(next(iter(books.values()))).difference(*groups.values()))
    assert starts == list(range(195, 240, 2))
    sites = {
        int(k): v
        for k, v in R["load"](R["BASE"]["CUT"] / "books-202-1500.json.gz")[
            "sites"
        ].items()
    }
    assert R["KEYS"] == tuple(f"{m}/{d}" for m in range(8) for d in (0, 3))
    support = {}
    witnesses = {}
    panels = {c: {(u, i) for u in g for i in range(3)} for c, g in groups.items()}
    for j, key in enumerate(R["KEYS"]):
        active = set()
        for c, group in groups.items():
            blocks = defaultdict(dict)
            for k in starts:
                entry, answer = reports(group, sites, books[1512, key][k])
                blocks[entry].setdefault(answer, k)
            mixed = [block for block in blocks.values() if len(block) > 1]
            for block in mixed:
                # The same multiset of receipts at every home even for these pairs.
                assert (
                    len(
                        {
                            tuple((h, bytes(sorted(w))) for h, w in answer)
                            for answer in block
                        }
                    )
                    == 1
                )
                panels[c].intersection_update(
                    (u, i)
                    for u in group
                    for i in range(3)
                    if len(
                        {dict(answer).get(u, b"")[:1] == bytes([i]) for answer in block}
                    )
                    == len(block)
                )
            if mixed:
                active.add(c)
                # Exhibit one local fact which the entrance words fail to force.
                left, right = list(mixed[0])[:2]
                u = next(u for u in group if dict(left).get(u) != dict(right).get(u))
                witnesses[j, c] = (
                    mixed[0][left],
                    mixed[0][right],
                    u,
                    next(
                        r
                        for r, (x, y) in enumerate(
                            zip(dict(left)[u], dict(right)[u], strict=True), 1
                        )
                        if x != y
                    ),
                )
        support[j] = active
    # For all six groups one fixed yes/no per group suffices.
    detectors = {3: 127, 8: 117, 1: 25, 9: 25, 2: 5, 6: 5}
    assert set(detectors) == set(groups) - set(SILENT)
    assert all((u, 0) in panels[c] for c, u in detectors.items())
    assert all(not support[j].difference(detectors) for j in support)
    # At least four stations are needed in this family of first-slot reports.
    for c, d in ((3, 8), (3, 1), (3, 6), (8, 1), (8, 6), (1, 6)):
        assert {u for u, i in panels[c]}.isdisjoint({u for u, i in panels[d]})
    assert support[15] == set()
    assert set(groups).difference(*support.values()) == set(SILENT)
    for i, j in enumerate(WITNESSES):
        c = PIVOTS[i]
        assert c in support[j] and support[j].isdisjoint(PIVOTS[i + 1 :])
        print(
            j,
            sorted(support[j]),
            "pivot",
            c,
            "two payments and witness",
            witnesses[j, c],
        )
    # Verify that the four zero reports are different enrolled sets.
    assert len({tuple(groups[c]) for c in SILENT}) == 4


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
