"""Passive source tests on the existing signed books. See PASSIVE_ORIGIN.md."""

from collections import Counter
from pathlib import Path
from runpy import run_path

G = run_path(str(Path(__file__).with_name("return_difference.py")))
X, Y = 3070, 2899
SITES = [1830, 4160, 2420, 1322, 572]
CLEAN = {3452, 4220}


def read(rows, contacts, initial):
    # One bit per possible even opening site. Carry every possible placement
    # together. Actual packet masks independently check the five selected bits.
    words = G["S"]["L"]["unpack"](rows)
    assert len(words) == len(rows) and 0 not in words
    signed = {u: [contacts[u][k % 8] for k in w] for u, w in words.items()}
    pred, order = G["P"]["ORIG"]["GRAPH"](signed)
    end = initial.copy()
    known, gains = {}, {}
    for e in order:
        u, i = e
        if signed[u][i - 1] > 0:
            packet = known[pred[e][-1]]
            gains[e] = packet & ~end[u]
            end[u] |= packet
        else:
            packet = end[u]
        known[e] = end[u]
        assert words[u][i - 1] >> 3 == sum(
            ((packet >> site) & 1) << j for j, site in enumerate(SITES)
        )
    return end, known, gains, pred, order


def past(stop, pred, order):
    result = {stop}
    for e in reversed(order):
        if e in result:
            result.update(pred[e])
    return result


def origins(bit, initial, gains, pred, order, stops):
    # The launch stores form the possible starts of a carrying path.
    # An issue is essential if every such path needs it.
    have = {u: ({u}, set()) for u in {v for v, _ in order} if initial[u] & bit}
    sent = {}
    for e in order:
        u = e[0]
        if e in gains:
            sender = pred[e][-1]
            if sender not in sent:
                continue
            sources, necessary = sent[sender]
            if u in have:
                old, keep = have[u]
                sources = old | sources
                necessary = keep & necessary
            have[u] = sources, necessary
        elif u in have:
            sources, necessary = have[u]
            sent[e] = sources, necessary | {e}
    (sx, ex), (sy, ey) = (sent[pred[e][-1]] for e in stops)
    return sx, sy, ex & ey


# Trace first acquisitions at the relays back to their own
# first receipt of the mark. A stored copy ends the trace.
def trace(stop, bit, initial, gains, pred):
    path = []
    e = stop
    while True:
        sent = pred[e][-1]
        path.append(sent)
        u = sent[0]
        if initial[u] & bit:
            return path[::-1]
        e = next(v for v in gains if v[0] == u and gains[v] & bit)
        assert e[1] < sent[1]


def trial(h, j, rows, contacts, initial):
    _, known, gains, pred, order = read(rows, contacts, initial)
    stops = [
        next(e for e in gains if e[0] == u and gains[e] & (1 << 572)) for u in (X, Y)
    ]
    x, y = stops
    after, new = known[x], gains[x]
    assert known[y] == after and gains[y] == new
    before = after ^ new
    first = before ^ ((1 << 580) | (1 << 2444))
    assert before.bit_count() == 187 and first.bit_count() == 185
    assert initial[X] == first and initial[Y] == before
    size = {1350: 54, 1852: 56, 3633: 12}.get(h, 10)
    assert new.bit_count() == size
    # The only possible common post-launch page writers are receipts where
    # a label could be new. Their three support sets give the seal obstruction.
    common = past(x, pred, order) & past(y, pred, order)
    assert {known[e] for e in common if gains.get(e)} == {first, before, after}
    senders = [pred[e][-1][0] for e in stops]
    assert senders[0] != senders[1]
    direct = senders[0] == Y or senders[1] == X
    if direct:
        earlier, later = (y, x) if senders[0] == Y else (x, y)
        assert pred[later][-1] == (earlier[0], earlier[1] + 1)
    else:
        assert x not in common and y not in common
    clean = set()
    while new:
        bit = new & -new
        new ^= bit
        sx, sy, necessary = origins(bit, initial, gains, pred, order, stops)
        tx, ty = (trace(stop, bit, initial, gains, pred) for stop in stops)
        assert bool(necessary) == bool(set(tx) & set(ty)) == direct
        if sx == sy and len(sx) == 1:
            assert sx == {3253}
            clean.add(bit.bit_length() - 1)
        if h == 3633 and j == 6 and bit == 1 << 572:
            assert sx == {3074, 3253} and sy == sx | {2414, 2569, 2573}
        if h == 3633 and bit.bit_length() - 1 in CLEAN:
            assert len(necessary) == {4: 6, 6: 0, 8: 5, 10: 5}[j]
            if j == 6:
                assert tx == [
                    (3253, 4),
                    (3434, 4),
                    (3251, 6),
                    (3432, 9),
                    (3249, 9),
                ]
                assert ty == [
                    (3253, 2),
                    (3074, 2),
                    (2901, 4),
                    (2732, 4),
                    (2569, 2),
                    (2730, 4),
                ]
    assert clean == (CLEAN if h == 3633 else set())
    return direct, size


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    _, links, *_ = G["Q"]["R"]["A"]["load"]()
    raw = G["data"](G["Q"]["DELTA"], G["DIGEST"])
    assert len(raw) == 2
    for n, (rev, muted, sites, low, pre, series) in enumerate(raw):
        assert rev == bool(n) and not muted and sites == SITES
        contacts = {
            u: [-v for v in row] + sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        state = {u: 1 << u if u % 2 == 0 else 0 for u in links}
        base_credit = 0
        unpack = G["S"]["L"]["unpack"]
        for batch in [low, *pre]:
            state = read(batch, contacts, state)[0]
            base_credit += sum(k % 8 >= 3 for k in unpack(batch).get(3253, b""))
        assert len(series) == 5 and {h for h, *_ in series} == set(G["Q"]["PANEL"])
        counts = Counter()
        labels = Counter()
        for h, step, tests in series:
            initial = read(step, contacts, state)[0]
            active = [t for extra, late, t in tests if not extra and not late]
            assert [t[0] for t in active] == [4, 6, 8, 10]
            for j, _, rows, *_ in active:
                if h == 3633 and j == 6:
                    assert (
                        base_credit + sum(k % 8 >= 3 for k in unpack(step)[3253]) == 22
                    )
                    first_four = [contacts[3253][k % 8] for k in unpack(rows)[3253][:4]]
                    assert first_four == [3434, -3074, 3074, -3434]
                direct, size = trial(h, j, rows, contacts, initial)
                counts[direct] += 1
                labels[direct] += size
        assert counts[True] == (11 if rev else 13) and sum(counts.values()) == 20
        assert labels[True] == (206 if rev else 316) and sum(labels.values()) == 568
        print("reverse", rev, "shared issue", counts, "first-stop placements", labels)


if __name__ == "__main__":
    check()
