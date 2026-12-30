"""Identify six preparations with two disjoint groups of readers."""

from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
run = run_path(str(HERE / "pages_run.py"))
rings = run_path(str(HERE / "rings.py"))
read = rings["read"]
DIGEST = "5bb79a2e9a7ca7f93ed36eac3883d89173df29ae8db6df23945bc2e2bf7bd3d6"
U, V, Z = run["READERS"]
W = run["WRITER"]


@cache
def addresses(rotation, desc):
    disc, xy, offset = read["lab"]["chart"](202, rotation, True)
    ids = {x: 2 * h + disc.distance[h] % 2 for h, x in xy.items()}
    incoming = {}
    for h, x in xy.items():
        if disc.distance[h] < 26:
            neighbours = sorted(read["near"](h), reverse=desc)
            incoming[x] = tuple((xy[v], read["near"](v).index(h)) for v in neighbours)
    return ids, incoming, offset


def copies(words, ids, incoming, sources):
    """Match actual receipts to issues by contact ordinal, without service dates."""
    initial = {x: 1 << k for k, x in enumerate(sources)}
    indices = {}
    choices = sorted(x for x, u in ids.items() if not u % 2 and x not in run["labels"](0))
    at = {x: 1 << k for k, x in enumerate(choices)}
    all_sites = (1 << len(at)) - 1

    def paid(x, door, n):
        if (x, door) not in indices:
            indices[x, door] = [i for i, v in enumerate(words[x]) if v % 8 == door]
        return indices[x, door][n]

    @cache
    def past(x, end):
        if not end:
            return initial.get(x, 0), 0, (0, 0, 0), None, at.get(x, 0), 0, 0
        mask, credit, serial, origin, seen, filled, wanted = past(x, end - 1)
        payload, k = divmod(words[x][end - 1], 8)
        if k < 3:
            assert mask == payload
        else:
            assert k < 6
            slot = k - 3
            y, side = incoming[x][slot]
            pos = paid(y, side, serial[slot])
            other, _, _, page, carry, offered, original = past(y, pos + 1)
            assert payload == other
            serial = tuple(n + (i == slot) for i, n in enumerate(serial))
            credit += 1
            joined = mask | other
            if joined == 3 and mask != 3:
                assert origin is None
                origin = (ids[x], credit)
            if origin is None:
                origin = page

            # In parallel, evaluate every possible third site on the same tickets.
            seen |= carry
            if joined & 3 == 3 and mask & 3 != 3:
                written = all_sites & ~seen
                assert not filled
                filled |= written
                if x == W:
                    wanted |= written
            wanted |= original & ~filled
            filled |= offered
            mask = joined
        return mask, credit, serial, origin, seen, filled, wanted

    try:
        rows = [past(x, len(words[x])) for x in (U, V, Z, W)]
        assert [r[1] for r in rows[:3]] == [19, 17, 20]
        good = rows[0][-1] & rows[1][-1]
        return [row[3] for row in rows], {x for x in choices if good & at[x]}
    finally:
        past.cache_clear()


def group_pair(word):
    groups = list(read["groups"](word))
    return groups[3], groups[5]


def identify(response, page, writer):
    if page is None or page[0] != writer:
        return None
    return {("blank", 13): 0, ("single", 13): 1, ("single", 12): 2,
            ("separated", 12): 3, ("late", 13): 4, ("separated", 13): 5}.get(
                (response, page[1]))


def reading(word):
    return {("12", "12"): "blank", ("012", "2"): "single",
            ("012", "02"): "separated", ("12", "012"): "late"}[group_pair(word)]


def audit():
    raw = gzip.decompress(run["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    stats = Counter()
    witnesses = {}
    predictions = {}
    common = None
    for record, test in zip(json.loads(raw), run["trials"](), strict=True):
        design, inner, outer, saved, terminal, final, lab, check = record
        assert tuple(design) == test
        assert len(bytes.fromhex(inner)) == len(bytes.fromhex(outer)) == 32
        rotation, desc, bits, ink, setting = test
        ids, incoming, offsets = addresses(rotation, desc)
        words = {x: bytes.fromhex(w) for x, w in zip(sorted(ids), saved, strict=True)}
        pages, viable = copies(words, ids, incoming, run["labels"](ink))
        key = rotation, desc, bits, setting
        if not ink:
            predictions[key] = viable
            common = viable if common is None else common & viable
        else:
            assert viable == predictions[key]
            assert run["labels"](ink)[2] in viable
        assert pages == [tuple(page) for _, page in terminal]
        assert pages[3] == (ids[W], 12 if setting in (2, 3) else 13)

        def local(x):
            h = ids[x] // 2
            sides = bytes(v % 8 for v in words[x])
            return tuple(read["decode"](h, offsets[h], desc, sides.hex()))

        left = identify(reading(local(U)), pages[0], ids[W])
        right = identify(rings["receiver"](local(Z), 1), pages[1], ids[W])
        if ink:
            assert pages[0] == pages[1] == pages[3]
            assert left == right == setting
            stats["identified"] += 1
        else:
            assert pages[:3] == [(ids[U], 19), (ids[V], 16), (ids[Z], 19)]
            assert left is None and right is None
            stats["local copies"] += 1
        stats["replayed pages"] += len(pages)

        # Exact prefix equality and equality of settled tape fingerprints in each window.
        tape = tuple(words[x] for x in (U, V, Z))
        info = (tape, [h for h, _ in terminal[:3]], final[:3], lab, check)
        if setting in (1, 3):
            witnesses[test[:-1], setting] = info
        elif setting in (2, 5):
            prior = 1 if setting == 2 else 3
            assert info == witnesses.pop((test[:-1], prior))
            stats["equal tapes", prior] += 1
    assert not witnesses
    stats["available sites"] = sum(not u % 2 for u in ids.values()) - 2
    stats["common sites"] = len(common)
    return stats


if __name__ == "__main__":
    print(audit())
