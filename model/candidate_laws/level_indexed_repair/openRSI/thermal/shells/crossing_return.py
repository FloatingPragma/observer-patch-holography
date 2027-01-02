"""Read all 4230 controls and the common clock intervals. See CROSSING_RETURN.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "load_echo.py"))
R = L["RUN"]
DIGEST = "c1c73e8ede60ee0ae9136d05d31d1104c435c198840f06cc7bfd5db6fae96b7c"


def readers(links, slots, loads, options, rev):
    """Build the clearance and isolated-pulse readers for one priority."""

    def advance(initial, sets, steps):
        d, e = (u.copy() for u in initial)
        for grants, books in zip(sets, steps, strict=True):
            L["CHECK"]["block"](links, rev, d, e, grants, books)
        return d, e

    def examine(initial, pre, trial):
        d, e = initial
        assays, pulse, end = trial
        jobs = L["inventory"](assays, slots, links, loads, d, e)
        earlier = sum(w % 8 >= 3 for b in pre for w in L["unpack"](b).get(2901, b""))
        before = b"".join(L["unpack"](b).get(3251, b"") for b in pre)
        after = L["unpack"](pulse).get(3251, b"")
        assert end == [0] * 13
        assert [slots[3251][w % 8 - 3] for w in before + after if w % 8 >= 3] == [
            3432,
            3434,
            3072,
        ]
        assert bool(before) == (earlier == 3)
        books.add(before + after)
        p = L["CHECK"]["A"]["path"](links, d, e, 2893)
        assert p[-1] == 3422 and set(p) & options[1] == {3422}
        L["CHECK"]["block"](links, rev, d.copy(), e.copy(), [2893], pulse)
        # Every receipt belongs to the unique live chain. Verify local order too.
        words = {u: iter(w) for u, w in L["unpack"](pulse).items()}
        for u, v in pairwise(p):
            pay = next(words[u])
            assert pay % 8 == links[u].index(v)
            assert next(words[v]) == pay - pay % 8 + 3 + slots[v].index(u)
        assert all(next(seq, None) is None for seq in words.values())
        if earlier == 3:
            assert 3251 not in p and len(p) == 4
        else:
            i, j, k = [n for n, u in enumerate(p) if u == 3251]
            assert (
                i == 6
                and p[i + 1] == 3434
                and (j - i, k - j) in ((10, 62), (8, 62), (4, 58))
            )
            mark = p.index(2901, i + 1)
            assert (len(p) - 1, j, k, mark) in (
                (91, 16, 78, 12),
                (89, 14, 76, 10),
                (81, 10, 68, 12),
            )
            stop = p.index(3251, mark + 1)
            y = (p[i + 1 : stop + 1].count(3251), p[stop - 1])
            assert y == {0: (1, 3434), 1: (2, 3072)}[earlier]
        return jobs, earlier, p

    books = set()
    return advance, examine, books


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert (
        sha256((HERE / "CROSSING_RETURN_PLAN.md").read_bytes()).hexdigest()
        == R["CROSS_PLAN"]
    )
    raw = decompress(R["CROSS_FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    _, links, hand, _, loads, _, stored = R["A"]["load"]()
    assert [rev for rev, _ in stored] == [False, True]
    for (rev, trials), (key, (prep, rows, held)) in zip(
        stored, json.loads(raw), strict=True
    ):
        assert rev == key
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        start = L["CHECK"]["A"]["start"](links, hand, loads, trials, "low", False)
        w = R["A"]["words"](trials, "low", False)
        for u, n in [(3251, 17), (2901, 36)]:
            assert sum(v % 8 >= 3 for v in w[u]) == n
        advance, examine, books = readers(links, slots, loads, start, rev)
        d, e = advance(start, R["common"](), prep)
        assert 4230 in e and len(loads - e) == 206
        donors = [
            u
            for u in sorted(links)
            if L["CHECK"]["A"]["path"](links, d, e, u)[-1] == 4230
        ]
        assert (
            len(links) == 6426
            and len(donors) == 209
            and 3251 not in donors
            and [row[0] for row in rows] == donors
        )
        counts = Counter()
        for h, step, trial in rows:
            state = advance((d, e), [[h]], [step])
            jobs, earlier, p = examine(state, [*prep, step], trial)
            assert jobs.keys() == (loads - e) | {4230} and jobs[4230] == 4027
            counts[earlier, len(p) - 1] += 1
        assert counts == {(0, 91): 42, (0, 89): 3, (1, 81): 90, (3, 3): 74}
        assert [(j, tuple(arm)) for j, arm, *_ in held] == list(
            product(range(2, 6), R["EARLY"])
        )
        for j, arm, pre, trial in held:
            state = advance(start, R["common"](tuple(arm), j), pre)
            jobs, earlier, p = examine(state, pre, trial)
            via = bool({1350, 1852}.intersection(arm))
            assert (earlier, len(p) - 1) == ((1, 81) if via else (0, 91))
            assert len(jobs) == 206 + len(arm)
            assert (4230 in jobs) == bool(arm)
        assert len(books) == 1
        print(rev, counts, "20 order tests", books.pop().hex())


if __name__ == "__main__":
    check()
