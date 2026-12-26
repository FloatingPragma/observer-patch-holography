"""Fresh kicks after a single change of preparation. No withdrawal or output filter."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from ...janus import network
from ...janus_carry.trial import encoded, neighbours
from . import law, reader, source, trial

RECORD = Path(__file__).with_name("prepare.json")


def tree(near, atlas):
    """First independent set of signed differences in the specified order."""
    rings, _, index = atlas
    groups = list(range(len(rings)))
    for k in range(3):
        for h, row in enumerate(near):
            a, b = [groups[index[h, row[i]]] for i in ((k+1) % 3, k-1)]
            if a != b:
                yield h, k
                groups = [a if i == b else i for i in groups]


def columns(near, atlas, launches, *, spread=False):
    """Two words only. Eliminate all directed exchanges in favor of averages."""
    rings, faces, _ = atlas
    relative = [reader.launch(log) for log in launches]
    old = reader.initial(near, rings, relative)
    other = [[(4*p.x+p.w) for p in log[0].reply.word] for log in launches]
    first, last = reader.initial(near, rings, other)
    a, b = old
    # Incoming/outgoing means after one forward and one reverse reflection.
    leaving, arriving = [], []
    for i, row in enumerate(faces):
        leaving.append((b[i]+last[i]+4*sum(a[j] for j in row)/len(row))/6)
        arriving.append((2*sum(3*b[j]+last[j] for j in row)/len(row)-a[i]-first[i])/6)
    once = [leaving, arriving]
    if not spread:
        return once, old

    def average(values):
        return [sum(values[j] for j in row)/len(row) for row in faces]

    x = reader.initial(near, rings, [[p.x for p in log[0].reply.word] for log in launches])
    twice = []
    for u, v, w in zip(old, x, (first, last), strict=True):
        changes = [s-t for s, t in zip(u, v, strict=True)]
        drift = average(average(changes))
        twice.append([(3*s-t+r+4*d)/6 for s, t, r, d in zip(u, v, w, drift, strict=True)])
    return twice, once


def predict(faces, initial, end, tap, mark):
    values = reader.forecast(faces, initial, end, "wave")
    if tap is not None:
        start, plus, minus = tap
        # The source changes two opposite outgoing amounts after this comparison.
        for f, m in ((plus, mark), (minus, -mark)):
            values[start+1][f] += Fraction(2*m, len(faces[f]))
        values = reader.forecast(faces, values[:start+2], end, "wave")
    return values


def energy(near, books, event, mark, stats, onset, unit):
    before = None
    for t in range(onset, len(books[0])-1, 2):
        data = [law.unpack(log[t].reply.pulses) for log in books]
        for a, row in enumerate(near):
            for d, j in enumerate(row):
                assert data[a][d][1] == data[j][(near[j].index(a)+1) % 3][0]
        scale = unit*15**((t-2)//2)
        after = Fraction(sum(b*b for row in data for _, b in row), scale**2)
        if before is not None:
            delta = 0
            if event and t == event[0]:
                _, h, k = event
                a, b = data[h][(k+1) % 3][0], data[h][k-1][1]
                delta = Fraction(4*mark*(a-b), scale)-8
                stats["work_"+str((delta > 0)-(delta < 0))] += 1
            assert after-before == delta
        before = after


def evaluate(near, atlas, books, event, stats, *, spread=False):
    rings, faces, index = atlas
    prepared, ordinary = columns(near, atlas, [log[:2] for log in books], spread=spread)
    onset = 6 if spread else 4
    end = (len(books[0])-onset-1)//2
    if end < 1:
        stats["censored"] += 1
        return None
    tap, mark = None, 0
    if event:
        t, h, k = event
        mark = network.side(books[h][t-2].reply.word[0].q, books[h][t-1].reply.word[0].q)
        plus, minus = [index[h, near[h][i]] for i in ((k+1) % 3, k-1)]
        tap = ((t-onset)//2, plus, minus)
    energy(near, books, event, mark, stats, onset, 6 if spread else 3)
    control = "once" if spread else "ordinary"
    cases = {"prepared": predict(faces, prepared, end, tap, mark),
             control: predict(faces, ordinary, end, tap, mark)}
    if tap:
        cases["silent"] = predict(faces, prepared, end, None, 0)
        cases["reversed"] = predict(faces, prepared, end, tap, -mark)
    forecast = cases["prepared"]
    first = {}
    for i, log in enumerate(books):
        local = [index[i, j] for j in near[i]]
        slots = reader.slots(near, i, [len(rings[f]) for f in local])
        hands = list(reader.calibrate(log))
        for s in range(1, end+1):
            t = onset+2*s
            measured = reader.measure(log, t, slots, passes=2 if spread else 1)
            for value, f in zip(measured, local, strict=True):
                assert value == forecast[s][f]
                if s == 1:
                    assert first.setdefault(f, value) == value
                stats["places"] += 1
                if tap and s > tap[0]:
                    stats["affected"] += value != cases["silent"][s][f]
            if t == len(log)-1:
                continue
            stats["answers"] += 1
            correct = trial.difference(forecast[s], *local[:2])
            for name, rows in cases.items():
                shift = trial.difference(rows[s], *local[:2])
                allowed = reader.comparison(log[t].reply, log[0].reply.word, hands[t-1], shift)
                stats[name+"_different"] += shift != correct
                stats[name+"_excluded"] += not allowed
                if name == "prepared":
                    assert allowed
    # One value per ring before the earliest kick can arrive. Remove the common shift.
    size = sum(map(len, faces))
    mean = sum(len(row)*first[f] for f, row in enumerate(faces))/size
    total = sum(len(row)*(first[f]-mean)**2 for f, row in enumerate(faces))
    average = sum(sum(first[g]-mean for g in row)**2/len(row) for row in faces)
    return total, average


def collect(level, *, spread=False):
    if not __debug__:
        raise RuntimeError("Enable the settlement checks")
    near = neighbours(level)
    atlas = reader.surface(near)
    pages, payloads, journals = sha256(), sha256(), sha256()
    controls = sha256()
    results = {}
    powers = []
    passes = 2 if spread else 1
    base = 16700000 if spread else 16500000

    def check(seed, event=None):
        drives = source.switches(near, *event[1:], start=event[0]) if event else None
        books = law.settle(level, seed, drives=drives, passes=passes)
        plain, count = trial.custody(books, near, payloads)
        assert results.setdefault("pulses_per_release", count) == count
        pages.update(encoded(plain))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        key = str(event[0]) if event else "free"
        power = evaluate(near, atlas, books, event, results.setdefault(key, Counter()), spread=spread)
        if power is not None:
            powers.append(power)
        return books

    for j in range(4 if spread and not level else 16):
        seed = base+100*level+j
        books = check(seed)
        if j == 0:
            for order in range(3):
                assert books == law.settle(level, seed, order=order, passes=passes)
        if j < 4 and not spread:
            ordinary = law.settle(level, seed)
            control, _ = trial.custody(ordinary, near, controls)
            controls.update(encoded(control))
            for log, other in zip(books, ordinary, strict=True):
                assert log[:2] == other[:2]
                assert list(reader.calibrate(log)) == list(reader.calibrate(other))
    if level:
        taps = list(tree(near, atlas))
        assert len(taps) == len(atlas[0])-1
        for i, start in enumerate((8, 10) if spread else (6, 8, 10)):
            for j, (h, k) in enumerate(taps):
                check(base+1000+100*i+j, (start, h, k))
    values = [str(sum(x)/len(x)) for x in zip(*powers, strict=True)]
    results.update(mean_power=values, pages=pages.hexdigest(), traffic=payloads.hexdigest(),
                   journals=journals.hexdigest())
    if not spread:
        results["controls"] = controls.hexdigest()
    return results


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--spread", action="store_true")
    spread = parser.parse_args().spread
    print(json.dumps([collect(i, spread=spread) for i in (0, 1)], indent=2))
