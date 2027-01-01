"""A comparison of two return spans at one observer."""

from dataclasses import replace
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from opening import prepare  # noqa: E402
from engine import Settlement  # noqa: E402


def compare(level, sites, reverse, late, tag=False):
    a = prepare(level, reverse_priority=reverse)
    x, p, *arms = sites
    active = np.zeros_like(a.active)
    active[sites] = True
    assert (
        a.active[sites].all() and x % 2 == 1 and all(t % 2 for t in arms) and p % 2 == 0
    )
    near = np.full_like(a.near, a.sink)
    priority = np.full_like(a.priority, -1)
    for u in sites:
        near[u] = [v if active[v] else a.sink for v in a.near[u]]
        peers = [v for v in a.priority[u] if v >= 0 and active[v]]
        priority[u, : len(peers)] = peers
    assert [v for v in priority[p] if v >= 0] == sorted([x, *arms], reverse=reverse)
    ready = a.hand.copy()
    ready[p] = near[p].tolist().index(x)
    ready[x] = near[x].tolist().index(p)
    chosen = arms[-1] if late else (arms[0] if len(arms) > 1 else None)
    for t in arms:
        ready[t] = (near[t].tolist().index(p) - (1 if t == chosen else 2)) % 3
    mask = np.zeros_like(a.mask)
    if tag:
        mask[arms[-1]] = 1

    stock = np.zeros_like(a.stock)
    stock[sites] = [4, 6] + [1] * len(arms)
    start = replace(
        a,
        active=active,
        near=near,
        priority=priority,
        hand=ready,
        stock=stock,
        mask=mask,
    )
    b = Settlement(start).advance()
    alt = Settlement(start).advance(reverse=True)
    assert b.settled and alt.settled and np.array_equal(b.tape, alt.tape)
    assert b.stock[sites + [a.sink]].tolist() == [1] * len(sites) + [8]
    journals = [list(b.journal(u)) for u in sites]
    assert journals == [list(alt.journal(u)) for u in sites]
    assert not b.page.any()
    return dict(
        level=level,
        sites=sites,
        reverse=reverse,
        late=late,
        tag=tag,
        bea=int(a.bea),
        x_journal=journals[0],
        all_journals=journals,
        x_marks=b.known[x].tolist(),
        addresses=[a.address(u) for u in sites],
        sink=a.sink,
        ready=ready[sites].tolist(),
        stock=stock[sites].tolist(),
        doors=near[sites].tolist(),
        priority=priority[sites].tolist(),
        words=[b.words(u).tobytes().hex() for u in sites],
    )


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Usage: python -IB acquire.py [--record]")
    rows = [
        compare(level, sites, reverse, late)
        for level, sites in [(2, [7, 0, 33]), (202, [3, 0, 5])]
        for reverse in (False, True)
        for late in (False, True)
    ]
    fields = {"all_journals", "x_journal", "x_marks", "tag", "bea"}
    original = [{k: v for k, v in r.items() if k not in fields} for r in rows]
    assert (
        sha256(
            (json.dumps(original, indent=2, sort_keys=True) + "\n").encode()
        ).hexdigest()
        == "961e788dddd454287d903855d2817f56ec31ad7fc84ef91c126bc9a7522589d9"
    )
    rows.extend(
        compare(level, sites, reverse, late)
        for level, sites in [(2, [25, 2, 37]), (202, [9, 2, 11])]
        for reverse in (False, True)
        for late in (False, True)
    )
    rows.extend(
        compare(202, [5, 0, 3, 7], reverse, late, tag)
        for tag in (False, True)
        for reverse in (False, True)
        for late in (False, True)
    )
    # Deduplicate the actual local records, excluding apparatus metadata.
    census = [
        (
            r["level"],
            tuple(json.dumps(j, sort_keys=True) for j in r.pop("all_journals")),
        )
        for r in rows
    ]
    assert len({books[0] for _, books in census}) == 6
    assert len({(level, books[0]) for level, books in census}) == 7
    assert len({books[1] for _, books in census}) == len(set(census)) == 20
    assert len({books[0] for _, books in census[16:20]}) == 1
    assert len({books[1] for _, books in census[16:20]}) == 4
    path = HERE / "books.json.gz"
    data = (json.dumps(rows, indent=2, sort_keys=True) + "\n").encode()
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("24 openings verified, both traversals.")


if __name__ == "__main__":
    main()
