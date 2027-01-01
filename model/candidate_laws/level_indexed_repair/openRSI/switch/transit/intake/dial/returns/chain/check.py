"""Reconstruct two causal counts directly from matched signed entries."""

from collections import defaultdict, deque
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RET = run_path(str(HERE.parent / "check.py"))
NEXT = run_path(str(HERE.parents[2] / "pulse" / "next.py"))
F, READ, TEST = NEXT["F"], RET["READ"], RET["TEST"]
LEAD = {5, 25, 27, 29, 31, 71}


def count(words, sink, old=False):
    """Advance a reader until it needs the next matching signed issue."""
    ready = deque(words)
    tape = {u: [] for u in words}
    mail = defaultdict(deque)
    jumps = []
    payments = ties = 0
    while ready:
        u = ready.popleft()
        w, seen = words[u], tape[u]
        i = len(seen)
        while i < len(w):
            inc, v = w[i]
            prev, high, run = seen[-1] if i else (0, 0, 0)
            if inc:
                inbox = mail[v, u]
                if not inbox:
                    break
                j, sent, mark, position = inbox.popleft()
                # The first count copies the issue label, then adds one.
                # The other counts handoffs alone along a longest causal path.
                value, here = sent + 1, max(high, mark + 1)
                if not old:
                    assert value >= prev and (not run or value > prev)
                    ties += int(run > 0 and here == high)
                    if here != mark + 1:
                        assert here == mark + 3
                        jumps.append((v, j + 1, u, i + 1, position, mark, sent, value))
                seen.append((value, here, 0))
                payments += 1
            else:
                value = prev + (2 if run and run % 3 == 0 else 0)
                seen.append((value, high, run + 1))
                if v != sink:
                    inbox = mail[u, v]
                    if not inbox:
                        ready.append(v)
                    inbox.append((i, value, high, run + 1))
            i += 1
    assert all(len(tape[u]) == len(w) for u, w in words.items())
    assert not any(mail.values())
    return tape, payments, jumps, ties


def closes(words, row, tape, before=None):
    """Keep every occupied intake and skip a new reader's first receipt."""
    residents = {int(u): z[0] for u, z in row["start"].items() if z[2] == 1}
    graph, _, _ = F["D"]["boundary"](words, residents, {}, True)
    dates = {}
    initial = {}
    damaged = gaps = 0
    for u, w in words.items():
        n = residents.get(u, 0)
        local = []
        after = tape[u]
        assert len(after) == len(w)
        for i, (inc, _) in enumerate(w):
            if not inc:
                continue
            n += 1
            d, h, _ = after[i]
            if i and w[i - 1][0] and d != after[i - 1][0]:
                # A previously empty station can keep its first payment
                # without paying before a later arrival.
                assert u not in residents and n == 2
            if (u not in residents and n == 1) or (i + 1 < len(w) and w[i + 1][0]):
                continue
            key = (u, n)
            local.append(key)
            assert d == h
            dates[key] = d
            if before is not None:
                initial[key] = before[u][i - len(w)][1]
        for a, b in pairwise(local):
            assert dates[b] > dates[a]
            gaps += 1
            if before is not None:
                damaged += initial[b] - initial[a] != dates[b] - dates[a]
    assert dates.keys() == set(graph) | {
        b for targets in graph.values() for b in targets
    }
    arrows = failed = 0
    for a, targets in graph.items():
        for b in targets:
            assert dates[b] == dates[a] + 1
            arrows += 1
            if before is not None:
                failed += initial[b] != initial[a] + 1
    return dates, arrows, gaps, initial, failed, damaged


def compare(key, panel, opening=None, reverse=False):
    words, row = panel
    # Each buyer receives at least six units. The two funded lanes
    # split by parity. All funded workers on the first lane must pay.
    assert all(z[2] in (0, 1) for z in row["start"].values())
    assert {u for u in NEXT["BUYERS"] if u % 2} == LEAD
    assert {u for u, w in words.items() if not w[0][0]} == LEAD
    tape, payments, jumps, ties = count(words, row["sink"])
    before = None
    if opening is not None:
        roster = {int(u): v for u, v in row["roster"].items()}
        if reverse:
            roster[27] = [roster[27][0], roster[27][1][::-1]]
        assert set(map(int, opening)) <= words.keys()
        full = {}
        for u, w in words.items():
            raw = bytes.fromhex(opening.get(str(u), ""))
            prefix = READ["S"]["answer"](u, raw, roster)
            n, j = row["start"][str(u)][:2]
            assert len(prefix) == n + j and sum(inc for inc, _ in prefix) == n
            full[u] = prefix + w
        before = count(full, row["sink"], old=True)[0]
    d, arrows, gaps, initial, failed, damaged = closes(words, row, tape, before)
    if opening is not None:
        assert failed == 59 and damaged == (91 if key == "B" else 80)
        for v in (186, 233):
            assert len({initial[e] - d[e] for e in d if e[0] == v}) == 1
        assert len({initial[e] - d[e] for e in d if e[0] == 110}) == 2
        assert [d[186, i] - d[186, 3] for i in range(3, 16)] == [
            2 * t for t in [0, 1, 6, 8, 20, 21, 32, 36] + RET["TAIL"][key]
        ]
        assert d[186, 5] - d[186, 4] == 5 * (d[186, 8] - d[186, 7])
        assert d[110, 22] - d[110, 21] == 2
        assert (
            d[110, 29] - d[110, 28]
            == 2 * {"A": 39, "B": 36, "0": 27, "5": 28, "14": 31}[key]
        )
        if key in ("A", "B"):
            assert [d[233, i] - d[233, 3] for i in (3, 4, 5)] == [0, 12, 20]
    if key == "plain/C/12-29":
        assert jumps == [(12, 151, 25, 119, 4, 51, 53, 54)]
    assert all((u, v, j) in ((12, 25, 4), (14, 5, 5)) for u, _, v, _, j, *_ in jumps)
    return (
        payments,
        arrows,
        len(d),
        gaps,
        len(jumps),
        ties,
        sum(j[4] == 4 for j in jumps),
    )


def five():
    records = READ["archive"](
        "marks", "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    initial = RET["archive"](
        "../marks/records.json.gz",
        "b58efe652eb17cc26bb86dfa70ba63d88122272a84db4086db84bdef3cfd852e",
    )
    panels = list(TEST["R"]["H"]["panels"]())
    refs = {"A": panels[2], "B": panels[3]}
    refs.update({str(k): p for k, p in TEST["extra"](panels[2])})
    assert records.keys() == initial.keys() == {"0", "1"}
    for mode, tests in records.items():
        for key in RET["CASES"]:
            panel = READ["panel"](tests[key], refs[key], mode == "1", key)
            yield (
                key,
                panel,
                initial[mode]["opening"]["B" if key == "B" else "A"],
                mode == "1",
            )


def controls():
    base = (NEXT["R"]["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(base).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    source = json.loads(decompress(base))
    outside = NEXT["read"](
        "outside", "c67e7dba7dc74d32df63c0830a65092274b88d5249842d23cf757eafd62fff69"
    )
    inside = NEXT["read"](
        "withheld", "12e401651fa05e4c47df99cf590f7dc23264049e6189f8e31e30fe0de584133a"
    )
    assert outside.keys() == inside.keys()
    assert {k for k in outside if k.startswith("turn/")} == {
        f"turn/{arm}/{pair}"
        for arm in "AB"
        for pair in ("0-5", "12-31", "14-29", "27-71")
    }
    for k, entry in outside.items():
        if k.startswith("turn/"):
            words, row = F["disclosed"](k, entry, source)
            roster = {int(u): v for u, v in row["roster"].items()}
            for u, raw in inside[k]["words"].items():
                assert int(u) not in words
                words[int(u)] = NEXT["S"]["answer"](int(u), bytes.fromhex(raw), roster)
            yield k, (words, row)


def main():
    pairs = ((k, (w, row)) for k, w, row, _ in NEXT["records"]())
    groups = [
        (five(), (10, 49514, 48534, 38220, 36150, 0, 4)),
        (pairs, (198, 1012258, 992602, 782536, 741280, 18, 63)),
        (controls(), (8, 40836, 40040, 31587, 29921, 1, 4)),
    ]
    fourth = 0
    for stream, expected in groups:
        rows = [compare(*args) for args in stream]
        totals = (len(rows), *map(sum, zip(*rows, strict=True)))
        fourth += totals[-1]
        totals = totals[:-1]
        print("Books, payments, arrows, closes, gaps, jumps, ties", *totals, flush=True)
        assert totals == expected
    assert fourth == 13


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
