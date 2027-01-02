"""Clock transfer when every handling can use its last two intakes."""

from runpy import run_path
from collections import Counter, defaultdict
from pathlib import Path
from functools import cache

R = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))
P, A, Q, D = (R[k] for k in ("P", "A", "Q", "EQS"))
U = R["U"]
TRAIN = R["TRAIN"]
SLOW = (1, 12, 54, 71, 84)


def ledger(chart, trial, panel, cut):
    sent, got, n, issue = A["ledger"](chart, trial, panel, cut)
    pairs = {(w, i): (n.get((w, i - 1), ()), v) for (w, i), v in n.items()}
    return sent, got, pairs, issue


def returns(at, e, pairs):
    u, p, s = (at[x] for x in (2034, 2045, 1941))
    paths = {(u, i, v): j for (u, v, _), (i, j) in e.items()}
    assert len(paths) == len(e)
    gaps = []
    for i in range(1, 80):
        a, b = (p, s) if i % 2 else (s, p)
        j = paths.get((u, i, b))
        if j is None or paths.get((b, j, u)) != i + 1:
            break
        if set(pairs[u, i][1]) & {p, s} != {a} or set(pairs[u, i + 1][1]) & {p, s} != {
            b
        }:
            break
        gaps.append(
            (("h", u, pairs[u, i]), ("f", u, b), ("h", b, pairs[b, j]), ("f", b, u))
        )
    return gaps


def record(chart, trial, at, panel, cut=80):
    sent, got, pairs, _ = ledger(chart, trial, panel, cut)
    e = A["matched"](sent, got)
    gaps = returns(at, e, pairs)
    return (*D["system"](e, pairs), gaps)


def merge(rows, delta):
    """First eliminate private dates, then share only duration variables."""
    labels, piv = {}, {}
    for local, eqs, *_ in rows:
        relabel = {j: labels.setdefault(k, len(labels)) for k, j in local.items()}
        for row in eqs.values():
            red = D["reduce"]({relabel[j]: v for j, v in row.items()}, piv)
            if red:
                piv[max(red)] = red
    return labels, piv, delta


@cache
def setup(rev):
    data = P["load"]()
    chart, at = P["layout"](202, False)
    panel = {U}
    for _ in range(4):
        panel |= {v for w in panel for v in chart[w][0]}
    trials = list(P["trials"](data[f"202/{rev}/0"]))
    return chart, at, panel, trials


def compare(cal, g):
    return R["compare"](cal, cal[2], g)


def build(rev):
    """Learn an elapsed interval from releases 0 and 54 at one mounting."""
    chart, at, panel, trials = setup(rev)
    rows = [record(chart, trials[i], at, panel) for i in (0, 54)]
    for row in rows:
        assert Q["ordered"](row, {}) == [4096] * len(row[-1])
    return merge(rows, rows[0][-1][1]), chart, at, panel


def assess(bundle, trial, core=False):
    """Certify gaps 1 to 21 in one ordinary-priority trial. Missing returns fail."""
    cal, chart, at, panel = bundle
    if core:
        panel = {at[x] for x in (2034, 2045, 1941)}
    sent, got, pairs, _ = ledger(chart, trial, panel, 24)
    edges = A["matched"](sent, got)
    R["witness"](edges)
    gaps = returns(at, edges, pairs)
    return [j < len(gaps) and compare(cal, gaps[j]) for j in range(21)]


# One extra unit of handling only at a first intake with these exact payers.
CHANGED = {
    ("h", u, ((), q)): 1
    for u, q in [
        (65158, (65157,)),
        (65176, (65155, 65165)),
        (65180, (65157, 65183)),
        (65176, (65155, 65165, 65183)),
        (65180, (65157,)),
        (65166, (65165,)),
        (65176, (65155, 65183)),
        (65178, (65173, 65183)),
    ]
}


def variation(sent, got, pairs, gaps):
    edges = A["matched"](sent, got)
    adj = defaultdict(list)
    lut = {}
    for (u, v, _), (i, j) in edges.items():
        k = lut.setdefault(("h", u, pairs[u, i]), len(lut))
        h = lut.setdefault(("f", u, v), len(lut))
        adj[u, i].append(((v, j), k, h, 1))
        adj[v, j].append(((u, i), k, h, -1))
    shared = lut, {}, adj, gaps[:21]
    assert Q["ordered"](shared, {}) == [4096] * 21
    return Q["ordered"](shared, CHANGED)


def through(word, count, chart, target=None):
    """Cut at the first issue to target at or after intake count.
    Without a target, cut before intake count+1, retaining the paid issues.
    """
    i = owed = 0
    listening = False
    for pos, wordbyte in enumerate(word):
        if wordbyte % 8 >= 3:
            i += int(not listening)
            owed += 1
            listening = True
        else:
            listening = False
            if i:
                owed -= 1
                assert owed >= 0
                if target is None and i == count and owed == 0:
                    return word[: pos + 1]
            if (
                target is not None
                and i >= count
                and chart[U][0][wordbyte % 8] == target
            ):
                return word[: pos + 1]
    raise AssertionError("Missing prefix boundary")


def split(chart, trial, panel, cut, prefix):
    books = {w: trial[w] for w in panel if w != U}
    others = ledger(chart, books, panel - {U}, cut)
    sender = ledger(chart, {U: prefix}, {U}, None)
    for dst, src in zip(others, sender, strict=True):
        assert dst.keys().isdisjoint(src)
        dst.update(src)
    return others


def relay(bundle, trial18):
    """Additional route calibration, using no U entry from intake eleven."""
    (labels, piv, delta), chart, at, panel = bundle
    prefix = through(trial18[U], 10, chart)
    sent, got, n, _ = split(chart, trial18, panel, 30, prefix)
    assert max(i for (u, i) in n if u == U) == 10
    e = A["matched"](sent, got)
    assert len(e) == 1002
    local = D["system"](e, n)
    union = merge([(labels, piv), local], delta)
    return union, chart, at, panel


def forecasts(bundle, prefix, others):
    """Do not pass the undisclosed U book to the route search."""
    cal, chart, _, panel = bundle
    assert U not in others
    led = split(chart, others, panel, 42, prefix)
    graph = R["links"](cal, *led[:3])
    estimates = []
    for route in R["ROUTES"]:
        key, date, waits = R["route"](cal, route, led, graph)
        assert key not in led[1] and key[:2] == (R["C"], U)
        estimates.append((key, date, led[0][key], all(d[-1] for d in waits)))
    return estimates


def audit(rev):
    bundle = build(rev)
    cal, chart, at, panel = bundle
    _, _, _, trials = setup(rev)
    opposite = list(P["trials"](P["load"]()[f"202/{rev}/1"]))
    extended = relay(bundle, trials[18])
    assert len(panel) == 31 and len(trials) == len(opposite) == 96
    assert (len(cal[0]), len(cal[1])) == ((409, 251), (389, 236))[rev]
    assert (len(extended[0][0]), len(extended[0][1])) == ((419, 260), (399, 245))[rev]
    # The original steady controls do not even observe this one ordered pair.
    missing = ((65157,), (65171,))
    for i in TRAIN:
        n = ledger(chart, trials[i], {U}, 80)[2]
        assert missing not in n.values()
    seen = set()
    initial = set()
    missing_count = 0
    dates = [Counter() for _ in R["ROUTES"]]
    for i, trial in enumerate(trials):
        prefix = through(trial[U], 11, chart, R["C"])
        others = {u: trial[u] for u in panel - {U}}
        estimates = forecasts(extended, prefix, others)
        assert all(cert for *_, cert in estimates)
        # Reveal the U receipts only now.
        assert all(P["reverse_intakes"](trial[u]) == opposite[i][u] for u in panel)
        assert assess(bundle, trial, core=True) == [False] + [True] * 20
        sent, got, n, _ = ledger(chart, trial, panel, 80 if i in (0, 54) else 42)
        edges = A["matched"](sent, got)
        paths = returns(at, edges, n)
        assert len(paths) >= 21
        seen.update(paths[1:21])
        initial.add(paths[0])
        occurrences = sum(n[U, j] == missing for j in range(9, 20))
        assert bool(occurrences) == (i in SLOW)
        missing_count += occurrences
        assert variation(sent, got, n, paths) == [4097] + [4096] * 20
        for k, (key, date, ticket, _) in enumerate(estimates):
            assert sent[key] == ticket
            assert got[key] == (date, ticket[1]) and date <= 22
            assert got[R["C"], U, key[2] + 1][0] > date
            dates[k][date] += 1
    assert missing_count == 13
    assert len(seen) == 6 and all(compare(cal, z) for z in seen)
    assert len(initial) == 2 and not any(compare(cal, z) for z in initial)
    assert dates == [
        {15: 22, 16: 48, 17: 20, 18: 6},
        {15: 40, 16: 33, 17: 2, 18: 21},
        {15: 5, 16: 12, 17: 37, 18: 36, 20: 6},
        {15: 6, 16: 18, 17: 31, 18: 32, 20: 9},
    ]
    return dates


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for rev in (0, 1):
        print("Level 202 panel", rev, audit(rev))
