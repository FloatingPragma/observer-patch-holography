"""Retrospective clock intervals. Pair the actual tickets, count intermediate events."""

from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import read_work as base  # noqa: E402


def between(start, end, dag):
    forward, backward, acyclic = dag
    assert acyclic

    def cone(node, edges):
        stack, visited = [node], {node}
        while stack:
            more = set(edges[stack.pop()]) - visited
            visited.update(more)
            stack.extend(more)
        return visited

    common = cone(start, forward) & cone(end, backward)
    assert {start, end} <= common
    return len(common) - 2


def run(fresh):
    held = base.load(HERE.parents[1] / "books.json.gz")
    old = base.load(HERE.parent / "books.json.gz")
    raw = base.load(HERE / ("held.json.gz" if fresh else "recall.json.gz"))
    sites = {int(h): site for h, site in held["sites"].items()}
    scores = (
        {"last": 12, "one": 18, "circuit": 24}
        if fresh
        else {"00": 12, "01": 12, "10": 24, "11": 0}
    )
    hist = {arm: Counter() for arm in scores}
    middle = {
        "00": 0,
        "01": 24,
        "10": 12,
        "11": 12,
        "last": 0,
        "one": 18,
        "circuit": 12,
    }
    anchors = set()
    offsets = Counter()
    correct = Counter()
    for m, runs in raw["trials"].items():
        first = base.book(held["modes"]["location"]["runs"][m]["words"])
        s = base.after_source(sites, base.join(first, base.book(old[m]["second"])))
        relay = base.book(old[m]["trials"]["true"]["relay"])
        for q, test in runs.items():
            for arm, answer in test["arms"].items():
                book = base.join(
                    relay, base.join(base.book(test["ask"]), base.book(answer))
                )
                rows, _, idx, _, _, dag, qt = base.incidence(s, book)

                def at(h, v):
                    return next(
                        i
                        for i, r in enumerate(rows)
                        if r[0] == h and r[3] >= 3 and r[2] == v
                    )

                end = at(51, 1747)
                counts = []
                for frame in (1826, 1828, 1833, 1835, 1837):
                    starts = [at(30, d) for d in (frame, frame + 1)]
                    (start,) = [i for i in starts if rows[i][4][0] == 15]
                    length = between(start, end, dag)
                    tickets = between(idx[rows[start][4]], idx[rows[end][4]], qt)
                    counts.append((length, tickets))
                    anchors.add((frame, rows[start][4]))
                x, y = 1 - (int(m) >> 1 & 1), 1 - (int(m) >> 2 & 1)
                p = int(q) % 2
                early = int(answer["51"] == "fdf8fb")
                values = (x, y, int(q) // 4, int(q) // 2 % 2, p)
                lengths = [a for a, b in counts]
                bases = (14, 12, 7, 5, 3)
                assert lengths == [b + v + 2 * early for b, v in zip(bases, values)]
                # In the alternative order each issue is identified with its
                # matching receipt. This changes paths through other stations.
                assert counts[-1][1] == 2 + 3 * p + 2 * early
                offsets[
                    counts[0][1] - 3 * x - 2 * early, counts[1][1] - 3 * y - 2 * early
                ] += 1
                output = int(lengths[-1] >= 5)
                recovered = [(a - b) % 2 for a, b in zip(lengths, bases)]
                xx, yy, hi, lo, inv = recovered
                right = [xx, yy, xx ^ yy][2 * hi + lo] ^ inv
                assert (output, tuple(recovered)) == (early, values)
                correct[arm] += int(output == right)
                hist[arm][counts[-1]] += 1
    assert correct == scores
    assert anchors == set(
        zip(
            (1826, 1828, 1833, 1835, 1837),
            [(15, 2, i) for i in (629, 630, 633, 634, 635)],
        )
    )
    assert offsets == ({(56, 43): 72} if fresh else {(56, 41): 96})
    print("First receipts", sorted(anchors), "ticket offsets", offsets)
    for k, c in hist.items():
        assert sum(c.values()) == 24
        assert sum(n * a for (a, b), n in c.items()) == 108
        assert sum(n * b for (a, b), n in c.items()) == 108
        assert sum(n for (a, b), n in c.items() if a in (4, 5)) == middle[k]
        print(
            "Arm",
            k,
            "event and ticket counts",
            sorted(c.items()),
            "correct",
            correct[k],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run(False)
    run(True)
