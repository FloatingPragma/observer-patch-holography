"""Reconstruct either missing contact book from other working observers."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from hashlib import sha256
from heapq import heappop, heappush
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
cold = run_path(str(HERE / "cold.py"))
ARCHIVE = HERE / "exterior.json.gz"
COLUMNS = (
    "cross", "ordered", "adjacent", "exterior", "unequal", "exterior_unequal",
    "rotations", "returned", "returned_unequal", "excluded", "visible_overflow",
    "hidden_overflow", "one_intake_order", "one_book", "bytes", "direct_receipts",
)


def split(book):
    """Date each contact by the dispatch it belongs to or immediately funds."""
    side = np.frombuffer(book, dtype=np.uint8) & 7
    issue = side < 3
    assert issue[-1] and np.max(side) < 6
    pos = np.arange(len(side), dtype=np.int32)
    last_receipt = np.maximum.accumulate(np.where(issue, -1, pos))
    finish = issue & (np.r_[~issue[1:], True] | ((pos-last_receipt) % 3 == 0))
    group = np.cumsum(finish, dtype=np.int32) - finish
    intake = np.cumsum(~issue & np.r_[True, issue[:-1]], dtype=np.int32)
    return tuple(group[side == i] for i in range(6)), intake[finish]


def component(links, start):
    """Use only the first two paid coincidences to calibrate a common interval."""
    near = defaultdict(set)
    for (u, v), (left, right) in links.items():
        assert len(left) == len(right) and left[0] == 0 and right[0] in (0, 1)
        if len(left) > 1 and (left[1], right[0], right[1]) == (1, 0, 1):
            near[u].add(v)
            near[v].add(u)
    group = {start}
    queue = [start]
    for u in queue:
        for v in near[u] - group:
            group.add(v)
            queue.append(v)
    return group


def solve(size, left, right, cost):
    """Solve date[right] - date[left] = cost by contracting components."""
    root = np.arange(size, dtype=np.int32)
    value = np.zeros(size, dtype=np.int32)
    while len(left):
        lo, hi = root[left], root[right]
        delta = cost + value[left] - value[right]
        same = lo == hi
        assert not delta[same].any(), "Inconsistent comparison circuit"
        if same.all():
            break
        left, right, cost = lo[~same], hi[~same], delta[~same]
        # At most one parent per higher root. Recheck all equations next pass.
        lower = np.minimum(left, right)
        higher = np.maximum(left, right)
        root[higher] = lower
        used = root[higher] == lower
        value[higher[used]] = np.where(left < right, cost, -cost)[used]
        while True:
            up = root[root]
            if np.array_equal(up, root):
                break
            value += value[root]
            root = up
    return root, value


def reconstruct(a, target, peer, books):
    """Use exterior contacts only to date dispatches, in local charts."""
    assert target not in books
    near, priority = a.near.tolist(), a.priority.tolist()
    sites, bases, spills = {}, {}, []
    size = 1  # Index zero is the common origin of the relative charts.
    for u, book in books.items():
        sites[u], ticks = split(book)
        if u == peer:
            own = ticks
        bases[u] = size
        spills.extend((size+1+np.flatnonzero(np.diff(ticks) == 0)).tolist())
        size += len(ticks)
    assert size < 2**30
    links = {}
    for u in sites:
        for k, v in enumerate(near[u]):
            if v in sites:
                slot = priority[v].index(u)
                links[u, v] = sites[u][k], sites[v][slot+3]
    eligible = component(links, peer)
    senders = near[target]
    assert len(set(senders)) == 3 and set(senders) <= eligible
    # Require reciprocal calibration, including the direction of the
    # zero difference. Disconnected endpoints cannot supply a unit here.
    for (u, v), (_, right) in links.items():
        if u in eligible and v in eligible:
            assert right[0] + links[v, u][1][0] == 1
    origins = np.array([bases[u] for u in eligible], dtype=np.int32)
    x = [np.zeros_like(origins)]
    y = [origins]
    shifts = [np.zeros_like(origins)]
    for (u, v), (left, right) in links.items():
        if u in eligible and v in eligible:
            x.append(bases[u]+left)
            y.append(bases[v]+right)
            shifts.append(np.full_like(left, right[0]))
    root, value = solve(size, np.concatenate(x), np.concatenate(y), np.concatenate(shifts))

    def contact(index):
        return list(zip(root[index].tolist(), value[index].tolist(), strict=True))

    def ports():
        incoming, outgoing = {}, {}
        for u in senders:
            incoming[u] = contact(bases[u] + sites[u][near[u].index(target)])
            outgoing[u] = contact(bases[u] + sites[u][3 + priority[u].index(target)])
        return incoming, outgoing

    labels, receipts = ports()
    counts = own[sites[peer][near[peer].index(target)]].tolist()
    if eligible != set(sites):
        return labels, counts, None, len(books)-len(eligible)
    # Check whether earlier contacts already date every overflow. Never add
    # a comparison edge for the mere passage of an unobserved service phase.
    if spills:
        end = np.array(spills, dtype=np.int32)
        assert np.all(root[end] == root[end-1])
        assert np.all(value[end] == value[end-1]+1)
    return labels, counts, (labels, receipts, len(spills)), 0


def predict(labels, peer):
    """Count distinct arrival groups strictly inside each covered interval."""
    by_root = defaultdict(lambda: defaultdict(list))
    for u, events in labels.items():
        for i, (g, t) in enumerate(events):
            by_root[g][u].append((t, i))
    known = {}
    for family in by_root.values():
        for (start, i), (end, j) in zip(family[peer], family[peer][1:]):
            if j != i+1:
                continue
            assert end > start
            inside = set()
            for u, events in labels.items():
                if u == peer:
                    continue
                rows = family[u]
                # All unconnected occurrences must lie outside the interval.
                lo = bisect_right(rows, (start, len(events)))
                hi = bisect_left(rows, (end, -1))
                before = rows[lo-1][1] if lo else -1
                after = rows[hi][1] if hi < len(rows) else len(events)
                if after-before-1 != hi-lo:
                    break
                inside.update(t for t, _ in rows[lo:hi])
            else:
                known[i] = 1 + len(inside)
    return known


def recover(incoming, outgoing, senders, first, early):
    """Date further components by matching real receipts of the target's replies."""
    undated = defaultdict(list)
    for u, events in incoming.items():
        for i, (g, t) in enumerate(events):
            undated[g].append((t, u, i))
    origins = {}
    arrivals = []

    def anchor(g, offset, now):
        if g in origins:
            return origins[g] == offset
        origins[g] = offset
        for t, u, i in undated.pop(g, []):
            if t+offset <= now:
                return False
            heappush(arrivals, (t+offset, u, i))
        return True

    if not anchor(0, 0, -1):
        return None
    used = dict.fromkeys(senders, 0)
    dates = {u: [] for u in senders}
    hand, spare, due = first, 3, -1 if early else 0
    while arrivals or spare:
        instant = due if spare else arrivals[0][0]
        if arrivals and arrivals[0][0] < instant:
            return None
        if instant != (-1 if early else 0) and (not arrivals or arrivals[0][0] > instant):
            raise AssertionError("Undated hidden overflow requires another clock comparison")
        while arrivals and arrivals[0][0] == instant:
            _, u, i = heappop(arrivals)
            if i != len(dates[u]) or (i and dates[u][-1] >= instant):
                return None
            dates[u].append(instant)
            spare += 1
        for _ in range(min(spare, 3)):
            v = senders[hand]
            if used[v] >= len(outgoing[v]):
                return None
            g, t = outgoing[v][used[v]]
            if not anchor(g, instant+1-t, instant):
                return None
            used[v] += 1
            hand = (hand+1) % 3
            spare -= 1
        due = instant+1
    if undated or any(used[u] != len(outgoing[u]) for u in senders):
        return None
    rank = {t: j for j, t in enumerate(sorted({t for row in dates.values() for t in row}), 1)}
    return {u: [rank[t] for t in row] for u, row in dates.items()}


def forecast(a, target, peer, exterior):
    labels, own, portal, excluded = reconstruct(a, target, peer, exterior)
    single = predict(labels, peer)
    guesses = {}
    early = False
    if portal is not None:
        incoming, outgoing, _ = portal
        # A first output in each recipient's opening group means the hidden
        # observer paid before its own first intake.
        exposure = {row[0] for row in outgoing.values()}
        assert exposure in ({(0, 0)}, {(0, 1)})
        early = exposure == {(0, 0)}
        for first in range(3):
            result = recover(incoming, outgoing, a.near[target].tolist(), first, early)
            if result is not None:
                guesses[first] = result
    common = {}
    if guesses:
        for i in range(len(own)-1):
            values = {row[peer][i+1]-row[peer][i] for row in guesses.values()}
            if len(values) == 1:
                common[i] = values.pop()
    return labels, own, single, guesses, excluded, None if portal is None else portal[2], common, early


def score(a, target, peer, result, hidden):
    """Only now open the recipient's entries to test the predictions."""
    labels, own, known, guesses, excluded, spills, resolved, _ = result
    groups, ticks = split(hidden)
    hidden_overflow = int(np.count_nonzero(np.diff(ticks) == 0))
    actual = {}
    for u in labels:
        slot = list(a.priority[target]).index(u)
        actual[u] = ticks[groups[slot+3]].tolist()
        assert actual[u][0] == 1
    # Order and coincidences within each connected component, in linear space.
    checks = defaultdict(dict)
    paired = defaultdict(int)
    for u, events in labels.items():
        for (g, t), measured in zip(events, actual[u], strict=True):
            assert checks[g].setdefault(t, measured) == measured
            paired[g, u] += 1
    for table in checks.values():
        values = [table[t] for t in sorted(table)]
        assert all(y > x for x, y in zip(values, values[1:]))
    n = sum(paired[g, u]*paired[g, v] for g in checks for u in labels for v in labels if u < v)
    total = sum(len(actual[u])*len(actual[v]) for u in labels for v in labels if u < v)
    truth = np.diff(actual[peer]).tolist()
    assert all(truth[i] == value for i, value in known.items())
    trials = [i for i in range(len(own)-1) if own[i] > 0]
    gaps = [i for i in trials if own[i+1]-own[i] != truth[i]]
    common = set(trials).intersection(resolved)
    if not excluded:
        first = next(x & 7 for x in hidden if (x & 7) < 3)
        assert guesses[first] == actual
        assert all(truth[i] == resolved[i] for i in common)
    return [total, n, len(trials), sum(i in known for i in trials),
            len(gaps), sum(i in known for i in gaps), len(guesses),
            len(common), len(common.intersection(gaps)), excluded, spills, hidden_overflow,
            int(bool(guesses) and all(books == actual for books in guesses.values()))]


def write_book(a, target, first, inputs, early, exterior):
    """Expand predicted intakes using prescribed slots and the public opening mask."""
    arrivals = defaultdict(list)
    for slot, u in enumerate(a.priority[target]):
        side = list(a.near[u]).index(target)
        labels = (b >> 3 for b in exterior[u] if (b & 7) == side)
        for t, payload in zip(inputs[u], labels, strict=True):
            arrivals[t].append((slot, payload))
    spare, mask, hand = 3, int(a.mask[target]), first
    book = bytearray()
    for t in range(int(not early), len(arrivals)+1):
        for slot, payload in arrivals.get(t, ()):
            book.append(8*payload + 3 + slot)
            mask |= payload
            spare += 1
        for _ in range(min(spare, 3)):
            book.append(8*mask + hand)
            hand = (hand+1) % 3
            spare -= 1
    assert spare == 0
    return bytes(book)


def direct_fields(a, target, peer, exterior):
    """Reconstruct the first door and credit of each issue toward the reader."""
    door = list(a.near[peer]).index(target)
    dates = []
    first = None
    c = 0
    for b in exterior[peer]:
        side = b & 7
        if side >= 3:
            c += 1
        else:
            if first is None:
                first = cold["reader"]["GATEWAYS"][side]
            if side == door:
                dates.append(c)
    return [first, dates]


def compare(trial, panel, stamps):
    level, _, priority = trial
    a = cold["reader"]["prepare"](level, reverse_priority=priority)
    for index in (1, 0):
        target, peer = ((0, a.bea), (a.bea, 0))[index]
        exterior = {u: b for u, b in panel.items() if u != target}
        result = forecast(a, target, peer, exterior)
        predicted = {}
        for first, inputs in result[3].items():
            predicted[first] = write_book(a, target, first, inputs, result[-1], exterior)
        dates = direct_fields(a, target, peer, exterior)
        # No field from the missing book has been used up to this point.
        summary = score(a, target, peer, result, panel[target])
        assert dates == stamps[index]
        if predicted:
            first = next(x & 7 for x in panel[target] if (x & 7) < 3)
            assert predicted[first] == panel[target]
        complete = int(len(set(predicted.values())) == 1)
        yield [*summary, complete, len(panel[target]), len(dates[1])]


def replay(trial, reverse=False):
    level, seed, priority = trial
    prepare, settlement, _, _ = cold["cap"]["cap"]["library"]()
    a = prepare(level, seed=seed, reverse_priority=priority)
    bank = settlement(a).advance(reverse=reverse)
    assert bank.settled
    panel = {int(u): bank.words(u).tobytes() for u in np.flatnonzero(a.active)}
    stamps = [cold["cap"]["direct"](bank, u, v) for u, v in ((0, a.bea), (a.bea, 0))]
    return bank.fingerprint(), panel, stamps


def acquire():
    originals = json.loads(gzip.decompress(cold["ARCHIVE"].read_bytes()))
    fresh = [(l, 109071, p) for l in range(4) for p in (False, True)]
    for j, trial in enumerate(cold["TRIALS"] + fresh):
        level, seed, priority = trial
        digest, books, stamps = replay(trial)
        if trial in fresh:
            assert replay(trial, True) == (digest, books, stamps)
        else:
            key, _, marks, old = originals[j]
            assert tuple(key) == trial and old == digest and stamps == marks
        scores = list(compare(trial, books, stamps))
        # Two complete fresh panels for verification without the native library.
        sample = None
        if level <= 1 and seed == 109071 and not priority:
            sample = [{str(u): b.hex() for u, b in books.items()}, stamps]
        yield [trial, digest, scores, sample]


def verify(raw):
    for trial, _, scores, sample in json.loads(raw):
        assert len(scores) == 2 and all(len(row) == len(COLUMNS) for row in scores)
        if sample:
            panel, stamps = sample
            books = {int(u): bytes.fromhex(b) for u, b in panel.items()}
            assert scores == list(compare(trial, books, stamps))
        yield trial, scores


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    if "--read" not in sys.argv:
        data = json.dumps(list(acquire()), separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with ARCHIVE.open("xb") as f:
                f.write(gzip.compress(data, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == data
    raw = gzip.decompress(ARCHIVE.read_bytes())
    print(sha256(raw).hexdigest(), len(raw), ARCHIVE.stat().st_size)
    groups = defaultdict(list)
    for (level, seed, _), scores in verify(raw):
        groups[seed == 109071, level].extend(scores)
    for key, scores in groups.items():
        print(key, np.array(scores, dtype=np.int64).sum(axis=0).tolist())
