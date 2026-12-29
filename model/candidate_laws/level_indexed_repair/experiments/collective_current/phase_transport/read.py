"""Audit actual payments against the contact prediction. No native engine imports."""

from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
theory = run_path(str(HERE / "translation.py"))
lab = theory["lab"]
near = lab["discs"]["near"]
add, line = lab["add"], lab["line"]
DIGEST = "347254fef848c8679b410d5cbda824c1f49909bbffbf8b0d3d91f5eb25d6829b"


def trials():
    raw = gzip.decompress(lab["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    for (design, inner, outer, records), promised in zip(
            json.loads(raw), lab["trials"](), strict=True):
        assert tuple(design) == promised
        assert len(bytes.fromhex(inner)) == len(bytes.fromhex(outer)) == 32
        if design[0] == 5:
            assert inner == outer
        yield promised, records


@cache
def panel(level, rotation, wide=False):
    disc, xy, _ = lab["chart"](level, rotation)
    keep, _ = lab["span"](level)
    return {xy[h]: disc.sparse(h) for h in sorted(xy) if disc.distance[h] <= keep + int(wide)}


def decode(h, offset, descending, word):
    """Report the local side, adding 3 only for a receipt."""
    neighbours = near(h)
    slots = sorted(neighbours, reverse=descending)
    for k in bytes.fromhex(word):
        assert k < 6
        if k < 3:
            yield (k + offset) % 3
        else:
            yield 3 + (neighbours.index(slots[k - 3]) + offset) % 3


def groups(word):
    """Positive evidence only. A following issue attests the end of a receipt group."""
    it = groupby(word, key=lambda x: x >= 3)
    current = None
    for incoming, block in it:
        if incoming:
            current = "".join(sorted(str(x - 3) for x in block))
        elif current is not None:
            yield current
            current = None


def local_books(design, records, wide=False):
    level, rotation, descending = design[:3]
    _, _, offset = lab["chart"](level, rotation)
    return {x: tuple(decode(u // 2, offset[u // 2], descending, word))
            for (x, u), (word, _) in zip(panel(level, rotation, wide).items(), records, strict=True)}


def cut(design, records, books):
    """Laboratory scoring only. The observers do not receive the cuts."""
    stop = lab["span"](design[0])[1]
    result = []
    pos = Counter()
    for t in range(stop):
        frame = {}
        for (x, u), (_, marks) in zip(panel(*design[:2]).items(), records, strict=True):
            assert len(marks) == stop and marks[t] in "0123"
            k = pos[x]
            pos[x] += int(marks[t])
            part = books[x][k:pos[x]]
            assert len(set(part)) == len(part) == int(marks[t])
            if (u - t) % 2:
                assert all(3 <= i < 6 for i in part)
                # Receipt slots refer to priority ranks in the original book.
                start = near(u // 2)
                offset = lab["chart"](*design[:2])[2][u // 2]
                senders = [start[(i - 3 - offset) % 3] for i in part]
                assert senders == sorted(senders, reverse=design[2])
                frame[x] = tuple(sorted(i - 3 for i in part))
            else:
                assert all(i < 3 for i in part)
                frame[x] = part
        result.append(frame)
    assert all(pos[x] == len(w) for x, w in books.items())
    return result


def compare(design, observed):
    level, rotation, _, mode, setting = design
    expected = None
    if not setting.startswith(("stock", "side")):
        expected = theory["frames"](mode, setting, len(observed))
    metrics = Counter()
    for t, frame in enumerate(observed):
        @cache
        def issue(x):
            return theory["predicted"](mode, t, x, expected[t + 2], expected[t])

        for x, u in panel(level, rotation).items():
            if (u - t) % 2 == 0:
                if expected is not None:
                    assert frame[x] == issue(x), (design, x, t)
                    metrics["issues"] += len(frame[x])
                continue
            payers = [add(x, e, 1 - 2 * (u % 2)) for e in lab["STEPS"]]
            for i, payer in enumerate(payers):
                if payer in frame:
                    assert (i in frame[payer]) == (i in frame[x])
                    metrics["matched"] += i in frame[x]
            if expected is not None:
                assert frame[x] == tuple(i for i, y in enumerate(payers) if i in issue(y))
                metrics["receipts"] += len(frame[x])
    return metrics


def audit():
    totals = Counter()
    ordinary = {}
    for design, records in trials():
        level, rot, desc, mode, setting = design
        books = local_books(design, records)
        observed = cut(design, records, books)
        totals.update(compare(design, observed))
        totals["openings"] += 1
        totals["books"] += len(books)
        key = level, rot, desc, mode
        if setting == "blank":
            ordinary[key] = observed
        if setting.startswith("meet"):
            end = 4 * int(setting[-1]) + 2
            assert observed[end - 1] != ordinary[key][end - 1]
            assert observed[end:] == ordinary[key][end:]
            totals["meetings"] += 1
            totals["followed"] += len(observed) > end
    return totals


if __name__ == "__main__":
    print(audit())
