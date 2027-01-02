"""Trace the two reports upstream of H. Test flight ambiguity on the paid books."""

from copy import deepcopy
from runpy import run_path
from pathlib import Path
from collections import Counter
from functools import cache
from itertools import pairwise
import json
import gzip
from hashlib import sha256
from graphlib import TopologicalSorter
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "phase_power.py"))


def acquire():
    lab = P["P"]["LAB"]
    runner = run_path(str(HERE / "acquire.py"))
    mount = run_path(str(HERE.parents[4] / "openRSI/commands/mark_native.py"))["mount"]
    pay = runner["SP"]["ACQ"]["PAY"]
    source = iter(P["load"]())
    tables = list(lab["designs"](6))
    for level, rev in ((202, False), (202, True), (5, False)):
        _, _, rings, chart, sites = lab["layout"](level)
        left, h = P["P"]["readers"](rings)["LM"]
        w = rings[1][4]
        for j in range(4, 8):
            base, nodes, _ = runner["prepare"](
                level, rev, chart, sites, rings, "---", tables[j - 1]
            )
            for flip in (False, True):
                priority = base.a.priority[:, ::-1].copy() if flip else base.a.priority
                op, at = mount(base.a, nodes, (h, h, left, h, left), priority)
                first = type(base)(op)
                for setting in ("ff-", "-f-", "of-"):
                    bank = deepcopy(first)
                    for u, z in lab["LAB"]["opening"](rings, setting):
                        ticket = pay(bank, at[u])
                        assert tuple(map(int, ticket[:2])) == (u, z)
                    while bank.credit[at[h]] < 8:
                        assert not bank.settled
                        bank.advance(limit=1, reverse=rev)
                    row = next(source)
                    assert row[:5] == [level, rev, j, flip, setting]
                    assert row[5] == bank.front[1, :8].tolist()
                    books = {u: bank.words(i).tobytes().hex() for u, i in at.items()}
                    assert (
                        row[6] == books[h]
                        and row[7] == books[w]
                        and row[8][0].startswith(books[left])
                    )
                    yield row[:5], books
    assert next(source, None) is None


@cache
def charts(level):
    _, _, rings, chart, sites = P["P"]["LAB"]["layout"](level)
    left, h = P["P"]["readers"](rings)["LM"]
    return left, h, chart


def report(key, data, ref):
    level, rev, j, flip, setting = key
    left, h, chart = charts(level)
    books = {int(x): bytes.fromhex(y) for x, y in data.items()}
    sends = {}
    arrivals = {}
    for u, book in books.items():
        out, priority = chart[u]
        if flip:
            priority = priority[::-1]
        cnt = Counter()
        for i, q in enumerate(book):
            cnt[q] += 1
            if q < 3:
                sends[u, out[q], cnt[q]] = i
            else:
                arrivals[u, i] = (priority[q - 3], u, cnt[q])

    @cache
    def past(u, i):
        if u == left:
            return [(sum(q >= 3 for q in books[u][:i]), ())]
        result = []
        for j, q in enumerate(books[u][:i]):
            if q < 3:
                continue
            edge = arrivals[u, j]
            if edge not in sends:
                continue
            for p, route in past(edge[0], sends[edge]):
                result.append((p, route + (edge,)))
        return result

    results = []
    for i, q in enumerate(books[h]):
        if q >= 3:
            paths = past(h, i + 1)
            best = max([0] + [v for v, r in paths])
            results.append((best, [r for v, r in paths if v == best]))

    assert len(books) == 166 and key == ref[:5]
    assert [p for p, _ in results] == ref[5]
    assert books[h].hex() == ref[6] and ref[8][0].startswith(books[left].hex())

    def path(nodes, ordinals):
        return tuple(
            (a, b, o) for (a, b), o in zip(pairwise(nodes), ordinals, strict=True)
        )

    early = (
        (left, 65277, 65252, 65163, 65166, h)
        if level == 202
        else (left, 1641, 1616, 1993, 1998, h)
    )
    late = (
        (left, 65173, 65178, 65183, 65176, h)
        if level == 202
        else (left, 1937, 2032, 2039, 2036, h)
    )
    first = path(early, (1, 1, 1, 1, 2))
    last = path(late, (2, 2, 3, 2, 3))
    if setting == "ff-":
        assert results[5][0] == 1
        assert [r for r in results[5][1] if len(r) <= 5] == [first]
    else:
        assert results[5][0] == 0
    assert results[7] == (3 + int(setting == "of-"), [last])

    # The same vertex represents the two endpoints of a paid message.
    graph = TopologicalSorter()
    aliases = {(u, i): (e[0], sends[e]) for (u, i), e in arrivals.items() if e in sends}
    assert all((e in sends) == (e[0] in books) for e in arrivals.values())

    def node(a):
        return aliases.get(a, a)

    for u, row in books.items():
        for i in range(len(row)):
            graph.add(node((u, i)))
            if i:
                graph.add(node((u, i)), node((u, i - 1)))
    times = {a: 3 * t for t, a in enumerate(graph.static_order())}
    slow = {frozenset((h, x)) for x in chart[h][1] if x != early[-2]}
    assert len(slow) == 2
    hs = [a for a in arrivals if a[0] == h]
    assert arrivals[hs[5]] == first[-1] and last[-1] in (
        arrivals[hs[6]],
        arrivals[hs[7]],
    )

    def fit(extra):
        dates = {
            (u, i): times[node((u, i))]
            for u, book in books.items()
            for i in range(len(book))
        }
        for a, send in aliases.items():
            flight = 1 + extra * int(frozenset((a[0], send[0])) in slow)
            dates[a] += flight
            assert dates[a] - dates[send] == flight
        assert all(
            dates[u, i - 1] < dates[u, i]
            for u, book in books.items()
            for i in range(1, len(book))
        )
        return dates

    unit, changed = fit(0), fit(1)
    assert all(unit[left, i] == changed[left, i] for i in range(len(books[left])))
    assert [changed[a] - unit[a] for a in hs[5:]] == [0, 1, 1]
    return len(aliases), hs.index(next(a for a in hs if arrivals[a] == last[-1])) + 1


def summary(native=False):
    raw = gzip.decompress((HERE / "upstream.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "ed09d8db8d7d76657526c7a43ed29182604e8c42218ae8e485af4615202ae78b"
    )
    data = json.loads(raw)
    assert len(data) == 72
    if native:
        assert json.loads(json.dumps(list(acquire()))) == data
    counts, slots = zip(
        *(report(k, d, r) for (k, d), r in zip(data, P["load"](), strict=True))
    )
    assert Counter(slots) == {7: 36, 8: 36}
    return dict(
        histories=len(data),
        matched=sum(counts),
        stamps=8 * len(data),
        late_slots=dict(Counter(slots)),
        changed_gaps=len(data),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("python3 -IB upstream.py [--native]")
    print(summary(len(sys.argv) > 1))
