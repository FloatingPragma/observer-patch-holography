"""Check the delay comparison against *every* paid path in each bounded opening."""
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "delay.py"))
LAB = D["A"]["L"]["LAB"]


def capture(mask, reverse, books, mirror):
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration
    from engine import Settlement

    def remember(base, a, b):
        trial, remap = registration(base, a, b)
        openings.append(trial)
        return trial, remap

    openings = []
    design = (202, 1, False, 4, mask)
    pairs, words = LAB["capture"](mirror, remember, design, reverse, (D["E"]["Y"],),
                                  stop=216, target=D["X"])
    op, = openings
    bank = Settlement(op).advance(limit=216, reverse=reverse)
    _, sites, keep, dist, offsets = LAB["panel"](202, 1, reverse)
    index = {name: i for i, name in enumerate(op.names)}
    inside = {2*index[sites[x]] + dist[sites[x]] % 2: x for x in keep}
    assert [bank.words(h).tobytes().hex() for h in inside] == words
    decode = D["A"]["R"]["PR"]["CIRCUIT"]["BOOK"]["READ"]["READ"]["decode"]
    for x, raw in zip(keep, words, strict=True):
        codes = bytes(v & 7 for v in bytes.fromhex(raw))
        name = sites[x]
        assert tuple(decode(name, offsets[name], False, codes.hex())) == books[x]

    size = bank.credit + bank.debit
    home = np.repeat(np.arange(len(size), dtype=np.int32), size)
    starts = np.cumsum(size) - size
    pos = np.arange(len(home), dtype=np.int32)
    code = bank.tape[pos + (bank.start[:-1]-starts)[home]] & 7
    peers = np.column_stack((op.near, op.priority))[home, code]
    fixed = {int(starts[k]+i): (x, i+1) for k, x in inside.items() for i in range(int(size[k]))}
    bank.advance(reverse=reverse)
    assert bank.settled and bank.fingerprint() == pairs[0][0]

    # A stable sort keeps the ordinal within each directed contact.
    def ordered(events, a, b):
        key = a[events].astype(np.int64)*len(size) + b[events]
        return events[np.argsort(key, kind="stable")]

    issue = ordered(pos[(code < 3) & (peers != op.sink)], home, peers)
    receipt = ordered(pos[code >= 3], peers, home)
    assert np.array_equal(home[issue], peers[receipt])
    assert np.array_equal(home[receipt], peers[issue])
    adjacent = pos[1:][home[1:] == home[:-1]]
    return len(pos), fixed, adjacent, issue, receipt


def layers(n, fixed, adjacent, issue, receipt):
    """Group edges by topological readiness for evaluating lower bounds."""
    local = np.zeros(n, dtype=bool)
    local[adjacent-1] = True
    other = np.full(n, -1, dtype=np.int32)
    other[issue] = receipt
    retained = np.zeros(n, dtype=bool)
    retained[list(fixed)] = True
    degree = np.zeros(n, dtype=np.int8)
    degree[adjacent] += 1
    degree[receipt] += 1
    todo = np.flatnonzero(degree == 0)
    seen = 0
    while len(todo):
        seen += len(todo)
        following = todo[local[todo]]+1
        sender = todo[other[todo] >= 0]
        receiver = other[sender]
        outside = ~retained[receiver]
        entry = ~outside & ~retained[sender]
        v = following[~retained[following]]
        yield ((v-1, v), (sender[outside], receiver[outside]), (sender[entry], receiver[entry]))
        degree[following] -= 1
        ready = following[degree[following] == 0]
        degree[receiver] -= 1
        todo = np.concatenate((ready, receiver[degree[receiver] == 0]))
    assert seen == n


def extend(panel, net, steps, gap, flight, unit, radius, cap):
    books, ranks, sent = panel
    n, fixed, adjacent, issue, receipt = net
    index = np.array(list(fixed))
    heads = [s for s, (u, i) in sent.items() if i == 1 or books[u][i-2] < 3]
    limits = None if cap is None else {s: cap for s in heads}
    extra = {}
    for _ in range(12):
        core = {}
        D["feasible"](books, ranks, sent, unit, flight, gap, radius, limits=limits,
                      exact=cap is None, excursions=extra, dates=core)
        # A sufficiently early start for unconstrained initial entries.
        values = np.full(n, min(core.values())-n*max(gap, flight), dtype=np.int64)
        values[index] = [core[v] for v in fixed.values()]
        origin = np.full(n, -1, dtype=np.int32)
        origin[index] = index
        failures = 0
        for local, transfer, entry in steps:
            for (a, b), cost in ((local, gap), (transfer, flight)):
                raise_at = values[b] < values[a]+cost
                u, v = a[raise_at], b[raise_at]
                values[v] = values[u]+cost
                origin[v] = origin[u]
            a, b = entry
            for i in np.flatnonzero(values[a]+flight > values[b]):
                last = origin[a[i]]
                path = fixed[last], fixed[b[i]]
                length = int(values[a[i]]+flight-values[last])
                extra[path] = max(length, extra.get(path, 0))
                failures += 1
        if not failures:
            # Check the full assignment directly, without using the path search.
            assert all(values[i] == core[v] for i, v in fixed.items())
            assert np.all(values[adjacent]-values[adjacent-1] >= gap)
            assert np.all(values[receipt]-values[issue] >= flight)
            return len(extra)
    raise AssertionError("No extension constructed")


def check(reverse):
    sys.path.insert(0, str(LAB["HERE"].parents[6]))
    sys.path.insert(0, str(LAB["HERE"].parents[3]))
    mirror = run_path(str(LAB["LAB"]["LAB"]["legacy"] / "mirror_run.py"))
    for mask, books, ranks, sent in D["panels"]():
        net = capture(mask, reverse, books, mirror)
        steps = list(layers(*net))
        _, fixed, _, issue, receipt = net
        mapping = {fixed[int(i)]: fixed[int(j)] for i, j in zip(issue, receipt, strict=True)
                   if int(i) in fixed and int(j) in fixed}
        assert mapping == sent
        for setting in ((11, 11, 77, 55, 33), (9, 11, 77, 55, 11), (1, 2, 14, 10, None)):
            count = extend((books, ranks, sent), net, steps, *setting)
            print(mask, reverse, net[0], len(issue), setting, count, flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--wide"]):
        raise SystemExit("Run with assertions. Use --wide for the second width.")
    check(bool(sys.argv[1:]))
