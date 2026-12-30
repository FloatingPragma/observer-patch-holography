"""Calibrate directed delays on early intakes, then time later reunions."""

from collections import defaultdict, Counter
from fractions import Fraction
import gzip
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
tracks = run_path(str(HERE / "tracks.py"))["tracks"]
FILE = HERE / "intakes.json.gz"


def early(book):
    # Stop once the second intake has closed. Keep all three immediate
    # odd-station issues to give the other end its second calibration.
    count = 0
    out = bytearray()
    for issue, group in groupby(book, key=lambda x: x & 7 < 3):
        part = bytes(map(int, group))
        if not issue:
            count += 1
        out.extend(part)
        if issue and count == 2:
            return out.hex()
    return None


def acquire(level, seed, near):
    from engine import Settlement, prepare
    opening = prepare(level, seed=seed, reverse_priority=seed % 2 == 0 or seed == 2815)
    bank = Settlement(opening)
    waiting = set(near)
    out = {}
    while waiting:
        bank.advance(limit=1, reverse=seed % 4 >= 2)
        assert not bank.settled
        for u in tuple(waiting):
            word = early(bank.words(u))
            if word is not None:
                out[str(u)] = word
                waiting.remove(u)
    return out


def calibrate(near, reverse, records):
    """Match the first two intakes, including initial undated issues."""
    sent, arrived = defaultdict(list), defaultdict(list)
    widths = {}
    links = set()
    assert set(map(int, records)) == set(near)
    for u in near:
        incoming = sorted((v for v in near[u] if v >= 0), reverse=reverse)
        raw = bytes.fromhex(records[str(u)])
        blocks = [(flag, list(group)) for flag, group in groupby(raw, key=lambda x: x & 7 < 3)]
        assert [flag for flag, _ in blocks] == ([True] if u % 2 == 0 else []) + [False, True] * 2
        n = 0
        widths[u] = []
        last = None
        for issue, words in blocks:
            assert 1 <= len(words) <= 3
            if issue:
                if n == 0 or u % 2 == 1:
                    assert len(words) == 3
                for x in words:
                    k = x & 7
                    assert last is None or k == (last + 1) % 3
                    last = k
                    v = near[u][k]
                    if v != -1 and (u % 2 or n < 2):
                        sent[u, v].append((n, x >> 3))
            else:
                n += 1
                widths[u].append(len(words))
                for x in words:
                    v = incoming[(x & 7) - 3]
                    arrived[v, u].append((n, x >> 3))
    assert set(arrived) == set(sent)
    for (u, v), paid in sent.items():
        received = arrived[u, v]
        assert [label for _, label in paid] == [label for _, label in received]
        stages = [(a, b) for (a, _), (b, _) in zip(paid, received, strict=True)]
        if u % 2:
            assert stages == [(1, 1), (2, 2)]
            links.add((u, v))
        else:
            assert stages in ([(0, 1)], [(0, 1), (1, 2)])
            if len(stages) == 2:
                links.add((u, v))
    # Every working edge has an odd-to-even reading at both dates.
    assert all((u, v) in links for u in near if u % 2 for v in near[u] if v >= 0)
    seen = {min(near)}
    stack = list(seen)
    while stack:
        for v in near[stack.pop()]:
            if v >= 0 and v not in seen:
                seen.add(v)
                stack.append(v)
    assert seen == set(near)
    return links, widths


def drift(near, links, segments, error):
    """Bound the late return relative to the early interval at station 67."""
    assert 0 <= error < 1 and segments[0][0][0] == segments[-1][0][0] == 67
    distance = {67: 0}
    queue = [67]
    for u in queue:
        for v in near[u]:
            if v not in distance and (u, v) in links and (v, u) in links:
                distance[v] = distance[u] + 1
                queue.append(v)
    ratio = (1 - error) / (1 + error)
    best = Fraction()
    histograms = []
    for side in (1, 2):
        hops = Counter()
        for event in segments[1:]:
            path = event[side]
            assert all((u, v) in links for u, v in zip(path, path[1:]))
            # On every even to odd step the early delay includes that
            # odd station's gap. The other first-date terms telescope.
            for u, v in zip(path, path[1:]):
                assert u % 2 != v % 2
                if v % 2:
                    assert distance[v] % 2 == 0
                    hops[distance[v] // 2] += 1
        histograms.append(hops)
        best = max(best, (1 - error) * sum(n * ratio**m for m, n in hops.items()))
    return best, histograms


def report(native=False):
    data = json.loads(gzip.decompress((HERE / "live.json.gz").read_bytes()))
    saved = {} if native else json.loads(gzip.decompress(FILE.read_bytes()))
    total = Counter()
    keys = set()
    for level, group in data.items():
        near = {int(u): r for u, r in group["near"].items()}
        for s, row in group["rows"].items():
            if "miss" in row:
                continue
            segments = tracks(near, row)
            if len(segments) < 2:
                continue
            key = f"{level}/{s}"
            keys.add(key)
            if native:
                saved[key] = acquire(int(level), int(s), near)
            links, widths = calibrate(near, row["reverse"], saved[key])
            calibrated = []
            for (event, left, right) in segments[1:]:
                count = sum(all((u, v) in links for u, v in zip(path, path[1:])) for path in (left, right))
                calibrated.append(count)
            print(key, len(links), calibrated)
            if s != "2815":
                total.update(calibrated)
            if key == "1/2942":
                assert widths[67] == [3, 3]
                assert [e[0] for e, _, _ in segments] == [67, 54, 14, 107, 67]
                assert [e[1] for e, _, _ in segments] == [510, 533, 563, 480, 513]
                assert [e[2] for e, _, _ in segments[1:]] == [69, 40, 25, 30]
                assert min(calibrated) >= 1
                assert sum(e[2] for e, _, _ in segments[1:]) == 164
                assert drift(near, links, segments, Fraction())[0] == 82
                bound, counts = drift(near, links, segments, Fraction(2, 3))
                assert bound == Fraction(13054, 9375)
                print("At two-thirds drift", bound, counts)
                # Without repeatability, interpolate through the observed
                # completion credits, including the intervening intake.
                dates = [segments[0][0][1]]
                increments = []
                for _, left, right in segments[1:]:
                    increments.extend((a == 67) + (b == 67)
                                      for a, b in zip(left[1:], right[1:], strict=True))
                for i, count in enumerate(increments, 1):
                    if count:
                        length = i + 1 - len(dates)
                        previous = dates[-1]
                        dates.extend(previous + Fraction(j * count, length)
                                     for j in range(1, length + 1))
                assert [dates[i] for i in (0, 162, 164)] == [510, 511, 513]
                assert dates[-1] - dates[0] == widths[67][1]
                assert all(a < b for a, b in zip(dates, dates[1:]))
    assert keys == set(saved) and "1/2942" in keys
    print("Segments by number of calibrated arms", dict(total))
    return saved, total


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Enable assertions. Use --native for replay.")
    if sys.argv[1:]:
        sys.path.insert(0, str(HERE.parents[2]))
        data, _ = report(True)
        if sys.argv[1:] == ["--record"] and not FILE.exists():
            with FILE.open("xb") as f:
                f.write(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))
        assert json.loads(gzip.decompress(FILE.read_bytes())) == data
    report()
