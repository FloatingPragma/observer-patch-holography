"""Verify the graph, terminal debits, two-sided working counts and harmonic bounds."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STUDY = run_path(str(HERE.parent / "profile.py"))["study"]


def graph():
    names, rows, _, forms = STUDY()
    assert not forms[639] and not forms[5929]
    sink = 2 * len(names)
    sites = sorted(rows)
    outlets = sorted((u, k) for u in sites for k, v in enumerate(rows[u]) if v == sink)
    assert len(sites) == 6426 and len(outlets) == 430
    seen, stack = {sites[0]}, [sites[0]]
    while stack:
        u = stack.pop()
        for v in rows[u]:
            if v != sink:
                assert u in rows[v]
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
    assert seen == set(sites)
    return sites, rows, outlets


def read(sites, rows, outlets, held):
    marked = set(outlets[::2])
    with gzip.open(HERE / ("held.json.gz" if held else "books.json.gz"), "rt") as f:
        archive = json.load(f)
    assert archive["sites"] == sites
    n = archive["grants"]
    assert (n, archive["seed"], archive["placement"]) == (
        163840 if held else 32768,
        1477,
        1,
    )
    hands = dict(zip(sites, archive["hand"], strict=True))
    assert all(h in range(3) for h in hands.values())
    expected = {
        "639/0": (12780, 4255),
        "639/1": (12786, 4239),
        "5929/0": (14643, 3977),
        "5929/1": (14652, 4065),
    }
    assert set(archive["rows"]) == ({"639/2", "5929/2"} if held else set(expected))
    for arm, record in archive["rows"].items():
        source, shift = map(int, arm.split("/"))
        counts = dict(zip(sites, record["counts"], strict=True))
        terminal = record["terminals"]
        assert set(terminal) == {f"{u}/{k}" for u, k in outlets}
        received = Counter()
        partial = 0
        for u, tally in counts.items():
            assert len(tally) == 6 and all(type(x) is int and x >= 0 for x in tally)
            sent = sum(tally[:3])
            start = (hands[u] + shift) % 3
            live = sorted(v for v in rows[u] if v in rows)
            assert sent - sum(tally[3:]) == (n if u == source else 0)
            triples, rem = divmod(sent, 3)
            partial += bool(rem)
            for k, v in enumerate(rows[u]):
                assert tally[k] == triples + ((k - start) % 3 < rem)
                if v in rows:
                    received[u, v] = tally[k]
                else:
                    stamps = terminal[f"{u}/{k}"]
                    if tally[k] == 0:
                        assert not stamps
                        continue
                    # The terminal debit ordinal follows from the local entry
                    # and credit. Consecutive issues from this door are three
                    # local debits apart.
                    first = 1 + (k - start) % 3
                    last = first + 3 * (tally[k] - 1)
                    assert len(stamps) == 2
                    for (entry, credit, byte), index in zip(
                        stamps, (first, last), strict=True
                    ):
                        assert entry - credit == index and byte % 8 == k
                        assert 0 <= credit <= sum(tally[3:])
            assert not any(tally[3 + len(live) :])
        for u, tally in counts.items():
            for k, v in enumerate(sorted(v for v in rows[u] if v in rows)):
                assert tally[3 + k] == received[v, u]
        assert sum(counts[u][k] for u, k in outlets) == n
        total = sum(counts[u][k] for u, k in marked)
        if held:
            assert total != 68500
            inferred = 639 if total < 68500 else 5929
            assert inferred == source
            if source == 639:
                assert 3 * total + 2 * partial < 3 * 68500
            else:
                assert 3 * total - 2 * partial > 3 * 68500
        else:
            assert (total, partial) == expected[arm]
        lo, hi = F(3 * total - 2 * partial, 3 * n), F(3 * total + 2 * partial, 3 * n)
        assert 0 < lo <= hi < 1
        print(arm, "marked:", total, "incomplete:", partial, "interval:", lo, hi)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    chart = graph()
    for held in (False, True):
        read(*chart, held)
