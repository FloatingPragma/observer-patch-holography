"""Compare paid orders to the next intervening mark on each untouched copy."""

from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path
from runpy import run_path
from hashlib import sha256
from gzip import decompress
import json

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
PAID = run_path(str(HERE.parent / "read.py"))
CTRL = run_path(str(HERE.parents[1] / "read.py"))
Q = A["Q"]
DIGEST = "c7c7fe44fb4d05a55e1b32d3125c875e0054b3b5e7c16f41a38f707c6c11dd6e"


def bursts(page, chart, v):
    for incoming, g in groupby(page, lambda w: w % 8 >= 3):
        yield (
            incoming,
            tuple(chart[v][1 if incoming else 0][w % 8 - 3 * incoming] for w in g),
        )


def trial():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == A["PLAN"]
    data = decompress((HERE / "offers.json.gz").read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    prefixes = {}
    raw = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    for row, case in zip(json.loads(data), A["CASES"], strict=True):
        level, scan, key, start, marks = row
        assert tuple(row[:3]) == case
        _, readers, circuits, chart, _ = layouts[level]
        groups = A["LAB"]["appointments"](readers, circuits)
        books, _ = Q["validate_release"](
            chart, circuits, key, raw[f"{level}/{scan}"][key]
        )
        initial = dict(zip(sorted(chart), start, strict=True))
        assert len(marks) == Q["LAB"]["COUNT"][level]
        for k, (lengths, offers) in enumerate(marks, 1):
            words = CTRL["check_prefix"](chart, books, lengths, readers[1], k)
            primary = [PAID["companion"](chart, words, books, r, k) for r in readers]

            def events(v):
                return bursts(books[v][len(words[v]) :], chart, v)

            for j, (arm, (full, probe)) in enumerate(zip(groups, offers, strict=True)):
                a, b, w = arm
                u, c, p, s = readers[j + 1]
                x, z = primary[j : j + 2]
                # A passive earlier prediction, using only the local intake
                # and no information from the unopened future of the far reader.
                incoming, now = list(bursts(words[b], chart, b))[-1]
                assert incoming and len(now) in (1, 2)
                forecast = len(now) - 1
                if k == 1:
                    prefix = words[u], words[c], words[b][: -len(now)]
                    assert prefixes.setdefault((level, scan, j, z), prefix) == prefix
                future = events(u)
                assert not next(future)[0]
                incoming, payers = next(future)
                assert incoming and s in payers
                y = int(c in payers)
                assert forecast == y
                # At the cut none of the following intervening intake is written.
                assert set(payers) == ({s, c} if y else {s}) and len(payers) == 1 + y
                local = PAID["recover"](chart, words, initial, arm, x, y)
                paid = PAID["review"](chart, words, arm, local, 20, full)
                cost = sum(paid)
                assert cost == 17 - x * y == PAID["minimum"](x, y, 20, 4, 8)
                # Two requests at B. The reply and the two sets of receipts
                # must reproduce the next free issue block at B.
                log, changes = probe
                assert log == [[b, 0, 0], [b, 0, 8 * (1 - y)]]
                receives = {
                    str(v): bytes([3 + chart[v][1].index(b)]).hex()
                    for v in (w, c)[: 1 + y]
                }
                issued = books[b][len(words[b]) : len(words[b]) + 1 + y]
                assert changes == {**receives, str(b): issued.hex()}
                assert next(events(b)) == (False, (w, c)[: 1 + y])
                assert (
                    sum(burst for burst, _ in bursts(words[b], chart, b)) == 2 * k - 1
                )
                assert (
                    sum(burst for burst, _ in bursts(words[c], chart, c)) == 2 * k - 1
                )
                assert words[c][-1] < 3 and words[b][-1] >= 3
                # C receives one payment from its third neighbour and
                # possibly from U and B. Its job for U comes last.
                (d,) = set(chart[c][0]) - {b, u}
                later = events(c)
                intake, contacts = next(later)
                assert intake and Counter(contacts) == Counter([d] + [u] * z + [b] * y)
                route = (d,) * z + (b,) + (u,) * y
                assert next(later) == (False, route)
                budget, door = initial[c]
                for event in words[c]:
                    if event < 3:
                        assert event == door and budget >= 2
                        door = (door + 1) % 3
                        budget -= 1
                    else:
                        budget += 1
                assert budget == 1 and chart[c][0][(door + 1 + z) % 3] == u
                # Identity of the actual payments, including ordinals.
                for src, dest in ((b, c), (c, u)):
                    send = chart[src][0].index(dest)
                    take = 3 + chart[dest][1].index(src)
                    assert words[src].count(send) == words[dest].count(take)
                yield (level, scan, k, j), key, (x, z, y), cost, int(not log[1][2])


def compare():
    panels = defaultdict(dict)
    test = Counter()
    later = Counter()
    second = {}
    for point, t, bits, cost, optional in trial():
        level, scan, k, j = point
        x, z, y = bits
        assert optional == y
        if x:
            assert 17 - cost == y
        fresh = t not in ("---", "bbb") and any(c not in "fo" for c in t)
        if fresh:
            test[level, x, 17 - x * z == cost] += 1
        if k == 1:
            second[level, scan, j, t] = (z, optional)
        else:
            u, v = second[level, scan, j, t]
            flip = int(u == v) * ((k - 1) % 2)
            assert (u ^ flip, v ^ flip) == (z, y)
            later[level, fresh] += 2
        panels[point][t] = (x, z, y, cost)
    print("Other 54 launches by level, gate, primary-only success", test)
    print("Further marks from the first response", later)
    assert sum(test.values()) == 2160 and sum(later.values()) == 4096
    assert sum(total for (_, _, ok), total in test.items() if not ok) == 600
    assert sum(total for (_, fresh), total in later.items() if fresh) == 3456
    assert len(panels) == 40
    # Use each triple exactly once per table. Only the association of the
    # near primary and far intervening bits changes.
    for (_, _, _, j), table in panels.items():
        assert len(table) == 64
        for third in "-fob":
            for z in (0, 1):
                groups = [[], []]
                for t, (x, p, y, bill) in table.items():
                    if p == z and t[2 - 2 * j] == third:
                        groups[x ^ y].append((t, x, p, bill))
                a, b = groups
                assert len(a) == len(b) == 4
                for side in range(3):
                    assert Counter(t[side] for t, *_ in a) == Counter(
                        t[side] for t, *_ in b
                    )
                assert Counter((x, p) for _, x, p, _ in a) == Counter(
                    (x, p) for _, x, p, _ in b
                )
                assert [sum(item[3] for item in panel) for panel in groups] == [66, 68]
    print(len(panels) * 8, "matched comparisons of four trials against four")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare()
