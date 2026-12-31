"""Check two disjoint timing calibrations, a diversion and a change of detector history."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import sys

S = run_path(str(Path(__file__).with_name("peer_series_read.py")))
D, P, K, A = S["D"], S["P"], S["K"], S["V"]["A"]
PINS = {
    "close": "e32d78e6adf51666d78bac8dbc2fd4f638fbc4570fbe29c424ceb70b880e7dc8",
    "trim": "ac41b63a282e898d5e6db9f7ecae7130f616a43b35a69bfff191fbf55fe2faad",
    "period": "0eb8f6d8c0e337d0274fadcb6cc4f1f9bdbd0adde8cf39ff463467670fd45d4b",
}
CONTACTS = ((170, 135), (264, 215), (217, 172), (211, 166))
# Extra count, additional duration at 172, additional duration at 166.
EXTRA = {"direct": (0, 9, 10), "one": (1, 2, 5), "two": (2, 0, 4),
         "split": (2, 2, 5), "three": (3, 0, 4)}


def triple(term):
    return term[0], term[1], term[3]


def project(path):
    counts = Counter()
    for term, n in path.items():
        counts[triple(term)] += n
    return dict(counts)


def witness(chart, books, edges, prior=""):
    """Build two strict time assignments. Only the second remembers the last entry."""
    rank = P["ranks"](chart, books, edges)
    for a, b, label, _ in edges:
        assert label == (*a[:2], b[1]) and a[1] == b[0]
        assert rank[b] == rank[a]+1
    # In a window k, put issues strictly between 16k-4 and 16k-3.
    # A payment reaches its recipient in the window of the same index.
    shifted = []
    for key, word in zip(books, K["entries"](chart, books), strict=True):
        scale = len(word)+1
        previous = None
        flag = bool(prior) and key == "135" and bytes.fromhex(prior)[-1] == 3+chart[135][1].index(174)
        for i, (event, issue) in enumerate(word, 1):
            t = 16*rank[event]
            if issue:
                left = right = (t-4)*scale+i
            else:
                slot = chart[event[1]][1].index(event[0])
                left = (t+2*(slot+1))*scale
                delay = flag and event[:2] == (170, 135)
                if delay:
                    shifted.append(event)
                right = left+int(delay)*scale
            if previous is not None:
                assert previous[0] < left and previous[1] < right
            previous = left, right
            flag = not issue and event[:2] == (174, 135)
    return shifted


def calibrate(chart, pulses, times):
    """Neither sample gets any of the mobile comparisons as equations."""
    assert len(pulses) == len({tuple(sorted(x.items())) for x in pulses}) == 29
    delta = A["add"](project(times[2]), project(times[1]), -1)
    for sample, first, turn, size in (
        (pulses[:14], (5, 0, 3), (0, 5, 2), 1014),
        (pulses[14:], (79, 110, 10), (110, 79, 8), 1007),
    ):
        panels = []
        for books in sample:
            P["S"]["ORDER"]["ledger"](books, chart, 6452)
            # Every sample starts at 135 with 100. No earlier flag can affect it.
            assert bytes.fromhex(books["135"])[0] == 3+chart[135][1].index(100)
            passages = A["local_passages"](chart, books, set(map(int, books)), False)
            edges = [(a, b, triple(t), payers) for a, b, t, payers in passages]
            assert not witness(chart, books, edges)
            panels.append(edges)
        cal = A["Calibration"](*panels)
        assert len(cal.basis) == size
        p, h, n = first
        labels = {(a, b): k for a, b, k, _ in panels[0]}
        unit = Counter([labels[first, turn], labels[turn, (p, h, n+1)]])
        assert cal.implies(A["add"](delta.copy(), unit, -1))
        yield cal, unit


def extra(chart, words):
    """The reply at 131 identifies exactly when the report at 168 is needed."""
    def issues(u, payer):
        tape = bytes.fromhex(words[str(u)])
        out, inbound = chart[u]
        assert tape[0] == 3+inbound.index(payer)
        return tuple(out[op] for op in tape[:tape.index(out.index(payer))] if op < 3)

    branch = issues(131, 170)
    other = issues(168, 131) if 168 in branch else ()
    assert branch in ((), (168,), (96, 168)) and other in ((), (213,))
    return len(branch)+len(other)


def route(chart, books):
    return S["W"]["C"]["R"]["follow"](D["roster"](chart), books, 170)


def shortened(chart, row, old):
    """Compare through the third receipt at 166, leaving the later route free."""
    before, after = (route(chart, r["books"]) for r in (old, row))
    cut = route(chart, row["cuts"]["166/3"]["prefix"])
    assert cut == after[:len(cut)]
    start = cut.index(98)
    assert before[:start] == after[:start]
    assert before[start:len(cut)+2] == [98, 129, 98, 133, 172, 211, 166]
    assert cut[start:] == [98, 133, 172, 211, 166]
    earlier = route(chart, row["cuts"]["172/3"]["prefix"])
    assert len(earlier) < start and earlier == before[:len(earlier)]


def compare(chart, samples, row, key, ref, original=None):
    n, m, name = key.split("/")
    trim, stop = original is not None, name == "stop"
    if trim:
        shortened(chart, row, original)
    if name == "direct":
        assert {k: row[k] for k in ref if k != "cuts"} == {k: ref[k] for k in ref if k != "cuts"}
    early = row["cuts"]["135/2"]["prefix"]
    assert early == ref["cuts"]["135/2"]["prefix"]
    d = S["reading"](chart, early)
    assert d == int(n)+int(m)-27
    S["assay"](chart, row, close=not stop, extra=trim)
    mounted = S["mounted"](row, [[170, 33 if name == "direct" else 34, 1]])
    adj = D["panels"](chart, mounted)
    edges = [(a, b, triple(t), p) for a, b, t, p in K["edges"](chart, mounted)]
    assert witness(chart, row["books"], edges, row["paid"]["135"]) == [(170, 135, 1)]
    for h, expected in ((135, [170, 100, 174, 170]), (215, [264, 260, 170, 264])):
        received = [chart[h][1][op-3] for op in bytes.fromhex(row["books"][str(h)]) if op >= 3]
        assert received == (expected[:3 if h == 135 else 2] if stop else expected)
    if stop:
        assert route(chart, row["books"])[-1] == 207
        return
    e = extra(chart, row["cuts"]["135/4"]["prefix"])
    expected, x, y = EXTRA[name]
    assert expected == e
    q = 66+d+e
    for (p, h), number in zip(CONTACTS, (q, q, q+x, q+y-int(trim)), strict=True):
        interval = project(D["path"](adj, (p, h, 1), (p, h, 2)))
        for cal, unit in samples:
            assert cal.implies(A["add"](interval.copy(), unit, -number))


def bridge(chart, row, prefix):
    """Match both traversals, retaining the inputs to each local delay."""
    chain = (170, 135, 174, 219, 264, 215)
    trip = route(chart, row["books"])
    crossings = [trip[i:i+len(chain)] for i in range(len(trip)-1)
                 if trip[i:i+2] == list(chain[:2])]
    assert crossings == [list(chain)]*2
    for p, h in zip(chain, chain[1:]):
        word = bytes.fromhex(row["books"][str(h)])
        assert len(word) == 8
        mark = 3+chart[h][1].index(p)
        assert [i for i, op in enumerate(word) if op == mark] == [0, 6]
        assert word[:2] == word[6:]
        for cycle in row["history"]:
            assert str(h) not in cycle["paid"]
            assert bytes.fromhex(cycle["books"][str(h)]) == word[:6]
        start = bytes.fromhex(prefix[str(h)])
        end = start+word[:6]
        assert start[-24:] == end[-24:]
        if h in (135, 215):
            assert start[-25:] != end[-25:]


def warm_returns(chart, row, old):
    """Check all four preliminary trips and the full history on the last one."""
    assert all(row[k] == old[k] for k in ("fill", "paid", "actions", "books", "prefix"))
    assert len(row["history"]) == 4
    page = old["grants"][0][1]
    ref = route(chart, old["books"])
    prefix = row["paid"]
    costs = []
    versions = {}
    for cycle in row["history"]:
        assert cycle["grant"] == [170, page, 1]
        free = cycle["books"]
        trip = route(chart, free)
        assert trip == ref[:len(trip)] and trip[-2:] == [215, 170]
        assert trip.count(170) == 4
        page += len(bytes.fromhex(free["170"]))
        assert cycle["park"] == [170, page, 1]
        # Check each grant page across trips and each exit of the reset.
        D["preparation"](chart, dict(cycle, books={}))
        paid = cycle["paid"]
        assert paid.keys().isdisjoint({"135", "215", "170"})
        prefix = S["W"]["join"](prefix, free)
        count = Counter()
        for (u, mark, _), v in cycle["actions"]:
            relative = mark-len(bytes.fromhex(prefix[str(u)]))-count[u]
            assert versions.setdefault(u, relative) == relative
            count.update([u, v])
        for h in free.keys() | paid.keys():
            tape = bytes.fromhex(free.get(h, "") + paid.get(h, ""))
            exits = [a for a in tape if a < 3]
            if exits:
                assert len(exits) == 3 and exits == [(exits[0]+j) % 3 for j in range(3)]
        prefix = S["W"]["join"](prefix, paid)
        costs.append(len(cycle["actions"]))
    assert len(set(costs)) == 1
    assert row["grants"] == [[170, page, 1]]
    bridge(chart, row, prefix)
    return sum(costs)


def check():
    chart, _, pulses, *_ = D["Z"]["inputs"]()
    samples = list(calibrate(chart, pulses, D["earlier"](chart)))
    refs = P["new_cases"](chart, "refit", S["PINS"]["refit"])
    close, trim, period = (P["new_cases"](chart, k, v) for k, v in PINS.items())
    grid = {f"{i}/{j}" for i in range(10, 14) for j in range(17, 21)}
    assert close.keys() == {f"{k}/{mode}" for k in grid for mode in set(EXTRA) | {"stop"}}
    assert trim.keys() == {f"{k}/{mode}" for k in grid for mode in ("two", "split")}
    assert period.keys() == {f"{i}/{j}/{m}" for i in (10, 13) for j in (17, 20)
                             for m in ("direct", "two", "split", "three")}
    for rows in (close, trim):
        for key, row in rows.items():
            ref = refs[key.rsplit("/", 1)[0]]
            compare(chart, samples, row, key, ref, close[key] if rows is trim else None)
    assert sum(warm_returns(chart, r, close[k]) for k, r in period.items()) == 3088
    print("Two calibrations. 80 returns, 16 diversions, 32 shorter routes. "
          "Both histories match for 24 entries on 16 further releases.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        sys.exit("Enable assertions. No arguments needed.")
    check()
