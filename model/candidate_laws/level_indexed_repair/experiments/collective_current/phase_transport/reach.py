"""Transfer the two readers without changing the address rule or the dates."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
run = run_path(str(HERE / "reach_run.py"))
pages = run_path(str(HERE / "pages.py"))
DIGEST = "f6cc5db3c34d91eb482d1702d6e09e6065f4cd477355b138d5d82204578bd9df"


def date(word):
    """First receipt of A and first union of A and B at an initially unmarked writer."""
    credit = seen = 0
    start = None
    for i, v in enumerate(word):
        bits, side = divmod(v, 8)
        if side < 3:
            assert seen == bits
            continue
        credit += 1
        if bits and start is None:
            assert bits == 1
            start = i, credit
        seen |= bits
        if seen == 3:
            assert start is not None
            return credit, credit - start[1], word[start[0]:]
    raise ValueError("no local pair")


def priority_control(word):
    """Count from the group containing A, without access to the launch or sphere."""
    blocks = [(outgoing, [x // 8 for x in block])
              for outgoing, block in groupby(word, key=lambda x: x % 8 < 3)]
    i = next(i for i, (outgoing, marks) in enumerate(blocks) if not outgoing and any(marks))
    opening = blocks[i][1]
    assert opening in ([1, 0], [0, 1])
    assert blocks[i + 1:i + 3] == [(True, [1, 1]), (False, [3])]
    assert blocks[i + 3][0]  # An issue closes the last receipt group.
    return 2 - opening.index(1)


def audit():
    raw = gzip.decompress(run["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    stats = Counter()
    witnesses = {}
    for (design, first, second), promise in zip(json.loads(raw), run["trials"](), strict=True):
        assert tuple(design) == promise
        level, radius, rot, desc, third, target = design
        probe = run["probe"]
        ids = probe["rim"](level, rot, 6)
        _, _, offset = probe["lab"]["chart"](level, rot)
        writer = ids[pages["W"]]
        assert first[0] == second[0]
        if level == 5:
            assert first == second
        for work, (early, marks, full, digest) in enumerate((first, second)):
            assert len(bytes.fromhex(digest)) == 32
            words = []
            for x, prefix, final in zip((pages["U"], pages["Z"]), early,
                                        (full[0], full[2]), strict=True):
                assert final.startswith(prefix)
                h = ids[x] // 2
                sides = bytes(v % 8 for v in bytes.fromhex(prefix))
                words.append(tuple(pages["read"]["decode"](h, offset[h], desc, sides.hex())))
            credit, gap, tail = date(bytes.fromhex(full[3]))
            assert marks[3] == [writer, credit]
            assert gap == priority_control(bytes.fromhex(full[3]))
            assert marks[0] == marks[1] == marks[3]
            if target in (1, 3):
                witnesses[promise[:-1], work, target] = full[:3], credit, tail
            elif target in (2, 5):
                prior = 1 if target == 2 else 3
                books, stamp, suffix = witnesses.pop((promise[:-1], work, prior))
                assert full[:3] == books and suffix == tail
                assert credit - stamp == (-1 if target == 2 else 1)
                stats[level, radius, "equal tails"] += 1
            a = pages["identify"](pages["reading"](words[0]), marks[0], writer)
            b = pages["identify"](pages["rings"]["receiver"](words[1], 1), marks[1], writer)
            if work == 0:
                stats[level, radius, "gap", gap] += 1
                stats[level, radius, "priority", desc, gap] += 1
                for name, result in zip(("first", "second"), (a, b), strict=True):
                    outcome = "right" if result == target else "missing" if result is None else "wrong"
                    stats[level, radius, name, outcome] += 1
            if work == 1:
                assert marks == first[1]
    assert not witnesses
    return stats


if __name__ == "__main__":
    print(audit())
