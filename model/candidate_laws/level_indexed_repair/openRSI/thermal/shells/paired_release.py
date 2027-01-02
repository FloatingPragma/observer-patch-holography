"""Compare paired transfers on 1477. Only the signed records are tested here."""

from collections import Counter, deque
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "third_grant.py"))
A, B = 2136, 1854
LOCAL = {A, B, 1721, 1993}


def walk(rows, start, links, reverse):
    """Consume each local posting in order, matching both ends including the mark."""
    books = {u: deque(bytes.fromhex(w)) for u, w in rows}
    assert len(books) == len(rows)
    path = [start]
    net = Counter()
    while books[path[-1]]:
        u = path[-1]
        mark, k = divmod(books[u].popleft(), 8)
        assert k < 3
        v = links[u][k]
        slots = sorted((w for w in links[v] if w in links), reverse=reverse)
        assert books[v].popleft() == 8 * mark + 3 + slots.index(u)
        net[u] -= 1
        net[v] += 1
        path.append(v)
    assert not any(books.values())
    assert net == Counter({start: -1, path[-1]: 1})
    return path


def check():
    raw = decompress((HERE / "outside_work.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == LAB["DIGEST"]
    _, links, _, _, _, _, _ = LAB["LAB"]["A"]["load"]()
    programs = LAB["LAB"]["PROGRAMS"]
    assert programs[2] == ((A,), (A,), (3647,))
    assert programs[5] == ((B, B), (3647,))
    panels = json.loads(raw)
    assert [rev for rev, _ in panels] == [False, True]
    for rev, rows in panels:
        cases = {}
        for j, (arm, blocks) in enumerate(rows):
            program = j % len(programs)
            if program in (2, 5):
                assert len(blocks) == len(programs[program]) + 1 + bool(arm)
                assert not any(blocks[:-3])  # private additions and first A grant
                cases[tuple(arm), program] = blocks[-3:]

        # Learn four local word substitutions from the two blank releases.
        blank_a, blank_b = (dict(cases[(), k][0]) for k in (2, 5))
        assert {
            u
            for u in blank_a.keys() | blank_b.keys()
            if blank_a.get(u) != blank_b.get(u)
        } == LOCAL
        forecasts = {}
        for arm in LAB["LAB"]["ARMS"]:
            source, later, test = cases[arm, 2]
            old = dict(source)
            assert all(old.get(u) == blank_a.get(u) for u in LOCAL)
            new = {u: w for u, w in old.items() if u not in LOCAL}
            new.update({u: w for u, w in blank_b.items() if u in LOCAL})
            forecasts[arm] = new, later, test

        for arm, prediction in forecasts.items():
            target, later, test = cases[arm, 5]
            assert prediction == (dict(target), later, test)
            first = walk(cases[arm, 2][0], A, links, rev)
            second = walk(target, B, links, rev)
            assert first[:3] == [A, 1993, 1852]
            assert second == [B, 1721, B] + first[1:]
            assert not (set(first[2:]) & LOCAL)
            follow = walk(later, 3647, links, rev)
            assert LOCAL.isdisjoint(follow) and LOCAL.isdisjoint(dict(test))
            assert first[-1] == (
                1852 if 1852 not in arm else 1350 if 1350 not in arm else 1354
            )
            # Later grants at the two outside meters test whether they can pay.
            paid = {
                u for u, w in test if u in (1354, 720) and bytes.fromhex(w)[0] % 8 < 3
            }
            assert paid == {
                meter for site, meter in ((1350, 1354), (1852, 720)) if site in arm
            }
            print(
                "reverse",
                rev,
                arm,
                "endpoint",
                first[-1],
                "payments",
                len(first) - 1,
                len(second) - 1,
                "follow-up",
                len(follow) - 1,
            )
        # The private job at 1350 alone changes neither early transfer.
        for k in (2, 5):
            assert cases[(), k][0] == cases[(1350,), k][0]
            assert cases[(), k][1] != cases[(1350,), k][1]
    LAB["check"]()  # Also check the prior controls and both ends of the later jobs.


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
