"""Read the tag from F alone, match the causal acknowledgements and price both jobs."""

from collections import defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
g = run_path(str(HERE / "guides.py"))
SHORT, LONG, JOBS, S, N, F, P, Q, K = (
    g[k] for k in ("SHORT", "LONG", "JOBS", "S", "N", "F", "P", "Q", "K")
)
B, E = SHORT[0], SHORT[-1]
CS = [c for _, c, _ in JOBS]


def read_book(words, chart):
    arrivals, issues = defaultdict(list), defaultdict(list)
    previous = {}
    local = {}
    for key, raw in words.items():
        u = int(key)
        near, order = chart[key]
        local[u] = []
        for j, word in enumerate(bytes.fromhex(raw), 1):
            assert 0 <= word < 6
            event = u, j
            previous[event] = [(u, j - 1)] if j > 1 else []
            if word < 3:
                v = near[word]
                issues[u, v].append(event)
                local[u].append(("out", v))
            else:
                v = order[word - 3]
                arrivals[v, u].append(event)
                local[u].append(("in", v))
    assert set(issues) == set(arrivals)
    for edge, starts in issues.items():
        for start, end in zip(starts, arrivals[edge], strict=True):
            previous[end].append(start)
    return local, previous


def follows(previous, event, earlier):
    nxt = [event]
    visited = set()
    while nxt:
        v = nxt.pop()
        if v == earlier:
            return True
        if v not in visited:
            visited.add(v)
            nxt.extend(previous[v])
    return False


def action(entry, chart):
    u, status, words = entry
    if status == 8:
        assert not words
        return None
    assert status == 0
    page, _ = read_book(words, chart)
    ((kind, v),) = page[u]
    assert kind == "out" and page[v] == [("in", u)] and len(page) == 2
    return u, v


def main(raw):
    rows, chart = raw["rows"], raw["chart"]
    assert len(rows) == 40
    prices, earlies, summaries = {}, {}, {}
    for key, r in rows.items():
        side, swap, n, t, mode = key.split("/")
        side, swap, n, t = map(int, (side, swap, n, t))
        early, _ = read_book(r["early"], chart)
        release, _ = read_book(r["release"], chart)
        final, past = read_book(r["clear"], chart)
        # Each controlled opportunity logs a paired successful ticket or an
        # empty refusal. Reconstruct the complete appointment page of every home.
        observed = defaultdict(str)
        for z in r["source"]:
            action(z, chart)
            for u, word in z[2].items():
                observed[u] += word
        assert dict(observed) == r["release"]
        assert all(
            r["release"].get(u, "").startswith(words) for u, words in r["early"].items()
        )
        assert all(
            r["clear"].get(u, "").startswith(words) for u, words in r["release"].items()
        )
        sequence = ((N, B, E), (E, N, B), (B, E, N))[side][:n]
        assert early.get(S, []) == (
            [] if mode == "substitute" else [("out", x) for x in sequence]
        )
        assert all(c not in release for c in CS)
        tag = [u for kind, u in early[F]]
        assert all(kind == "in" for kind, _ in early[F])
        has_near = N in sequence
        expected = ([N, P] if sequence.index(N) < t else [P, N]) if has_near else [P]
        assert tag == expected
        certified = has_near and mode != "divert"
        assert (("out", N) in release[F]) == certified
        have_pair = certified and n >= 2
        wanted = [False, False]
        if certified and n == 3:
            wanted = [True, True]
        elif have_pair:
            wanted[side ^ swap] = True
        if certified:
            assert release[F][-1] == ("out", N)
            assert release[N][-3:] == [("out", K), ("out", S), ("in", S)]
            assert release[S][-4] == ("in", N) and set(release[S][-3:]) == {
                ("out", u) for u in (N, B, E)
            }
        for j, (merge, c, w) in enumerate(JOBS):
            assert final.get(c, []) == ([("in", merge)] if wanted[j] else [])
            if wanted[j]:
                assert follows(past, (c, 1), (F, 2))
            assert not final.get(w, [])
        for bid, entries in r["bids"].items():
            money = list(map(int, bid.split("/")))
            results = [action(x, chart) for x in entries]
            for j, (_, c, w) in enumerate(JOBS):
                assert results[j] == (
                    (c, w) if money[j] >= 2 - int(wanted[j]) else None
                )
        if mode == "source" and certified:
            discounted = sum(action(z, chart) is not None for z in r["bids"]["1/1"])
            assert 1 + discounted == len(early[S])
        prices[key] = tuple(
            min(
                int(bid.split("/")[j])
                for bid, entries in r["bids"].items()
                if action(entries[j], chart) is not None
            )
            for j in range(len(JOBS))
        )
        earlies[key] = tuple(tag)
    for swap in (0, 1):

        def sample(side, n, t=1, mode="source"):
            key = f"{side}/{swap}/{n}/{t}/{mode}"
            return earlies[key], tuple(2 - x for x in prices[key])

        principal = [sample(i, 2) for i in (0, 1)]
        controls = [sample(0, 1), sample(1, 3)]
        assert [t for t, _ in principal] == [t for t, _ in controls]

        def stats(group):
            patterns = [x for _, x in group]
            marginals = [
                Fraction(sum(x[i] for x in patterns), len(group)) for i in range(2)
            ]
            joint = Fraction(sum(a * b for a, b in patterns), len(group))
            return *marginals, joint, joint / (marginals[0] * marginals[1])

        half = Fraction(1, 2)
        assert stats(principal) == (half, half, 0, 0)
        assert stats(controls) == (half, half, half, 2)
        summaries[swap] = stats(principal), stats(controls)
        for i in (0, 1):
            assert sample(i, 2, 1, "substitute") == principal[i]
            assert sample(i, 2, 1, "divert") == (principal[i][0], (0, 0))
            assert sample(i, 2, 0)[1] == sample(i, 2, 3)[1] == principal[i][1]
        assert sample(0, 2, 0)[0] == sample(1, 2, 0)[0]
        assert sample(0, 2, 3)[0] == sample(1, 2, 3)[0]
    print(
        "40 preparations; every paid tag precedes the priced capture on a bilateral causal chain."
    )
    print(
        "Two grants: marginals 1/2 and 1/2, double 0. Matched one/three mixture: double 1/2."
    )

    return earlies, prices, summaries


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    main(json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes())))
