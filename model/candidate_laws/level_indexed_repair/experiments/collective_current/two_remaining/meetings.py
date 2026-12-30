"""Forecast after the first double arrival. Compare two independent arms."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "read.py"))
windows = run_path(str(HERE / "windows.py"))["windows"]


def first_pair(near, inlet, words, initial, clocks, pair):
    """Compare prefixes through the first double receipt. Ignore the final doors."""
    door, credit = initial.copy(), clocks.copy()
    pos = Counter()
    for u, seq in words.items():
        first = len(seq) - pair[u]
        pos[u] = first
        for code in seq[:first]:
            if code & 7 < 3:
                assert door[u] == code & 7
                door[u] = (door[u] + 1) % 3
            else:
                credit[u] += 1
    while True:
        progress = False
        for u in sorted(pair):
            if pos[u] == len(words[u]):
                continue
            k = words[u][pos[u]] & 7
            if k >= 3:
                continue
            assert k == door[u]
            v = near[u][k]
            if v < 0:
                # After the first collection a second arrival together
                # is impossible. Still check independent working options.
                continue
            assert pos[v] < len(words[v])
            r = words[v][pos[v]] & 7
            if r < 3 or inlet[v][r - 3] != u:
                continue
            door[u] = (door[u] + 1) % 3
            pos[u] += 1
            pos[v] += 1
            credit[v] += 1
            progress = True
            if pos[v] >= len(words[v]) - pair[v] + 2 and words[v][pos[v] - 2] & 7 >= 3:
                return v, door, credit, pos
        if not progress:
            return None


def propagate(near, inlet, locations, before, dates):
    """From two current excesses on the same lane predict later slots and dates."""
    path = defaultdict(list)
    door, clock = before.copy(), dates.copy()
    assert len(locations) == 2 and locations[0] % 2 == locations[1] % 2
    meetings = []
    hops = 0
    while locations:
        arrivals = defaultdict(list)
        for u in locations:
            k = door[u]
            door[u] = (k + 1) % 3
            path[u].append(k)
            v = near[u][k]
            if v != -1:
                arrivals[v].append(u)
        hops += 1
        locations = []
        for v, payers in arrivals.items():
            entries = sorted(inlet[v].index(u) + 3 for u in payers)
            path[v].extend(entries)
            clock[v] += len(entries)
            locations.extend([v] * len(entries))
            if len(entries) == 2:
                meetings.append((v, clock[v], hops, tuple(sorted(payers))))
                hops = 0
    return dict(path), meetings


def separate(near, origin, before):
    """Alternative after the split. The arms no longer share door changes."""
    ready = before.copy()
    left = ready[origin]
    ready[origin] = (left + 2) % 3
    sites = [near[origin][left], near[origin][(left + 1) % 3]]
    return independent(near, sites, ready, 1)


def independent(near, positions, ready, hops=0):
    sites = list(positions)
    private = [ready.copy(), ready.copy()]
    while -1 not in sites:
        prior = tuple(sorted(sites))
        for i, u in enumerate(sites):
            k = private[i][u]
            private[i][u] = (k + 1) % 3
            sites[i] = near[u][k]
        hops += 1
        if sites[0] == sites[1] and sites[0] != -1:
            return sites[0], hops, prior
    return None


def compare(near, row, reverse):
    inlet = {u: sorted((v for v in ns if v >= 0), reverse=reverse) for u, ns in near.items()}
    active = {int(u): item for u, item in row["records"].items()}
    words = {u: bytes.fromhex(active[u][1]) if u in active else b"" for u in near}
    initial = dict(zip(sorted(near), map(int, row["start"]), strict=True))
    clocks = {u: rec[0] for u, rec in active.items()}
    result = Counter()
    union = Counter()
    events = []
    for key, pair in windows(near, words, reverse):
        result["windows"] += 1
        union |= pair
        suffix = {u: words[u][-n:] for u, n in pair.items()}
        before = initial.copy()
        for u, seq in words.items():
            early = seq[:len(seq) - pair[u]]
            for byte in early:
                if byte & 7 < 3:
                    assert byte & 7 == before[u]
                    before[u] = (before[u] + 1) % 3
        start = "".join(str(before[u]) for u in sorted(near))
        raw = {str(u): w.hex() for u, w in suffix.items()}
        mobile, _, _ = reader["compare"](near, start, row["end"], raw, reverse)
        positives = []
        for u, seq in suffix.items():
            n = mobile.get(u, 0)
            for i, byte in enumerate(seq):
                n += 1 if byte & 7 >= 3 else -1
                assert 0 <= n <= 2
                if i and byte & 7 >= 3 and seq[i - 1] & 7 >= 3:
                    positives.append(u)
            assert n == 0
        outcome = first_pair(near, inlet, words, initial, clocks, pair)
        if outcome is None:
            assert not positives
            continue
        origin, door, dates, pos = outcome
        result["with_pair"] += 1
        expected, returns = propagate(near, inlet, [origin, origin], door, dates)
        observed = {u: [k & 7 for k in seq[pos[u]:]] for u, seq in words.items() if pos[u] < len(seq)}
        assert observed == expected
        assert sorted(positives) == sorted([origin] + [e[0] for e in returns])
        result["entries"] += sum(map(len, expected.values()))
        result["returning"] += bool(returns)
        result["returns"] += len(returns)
        first = (returns[0][0], *returns[0][2:]) if returns else None
        control = separate(near, origin, door)
        result["ties"] += control == first
        result["tied_reunions"] += bool(first) and control == first
        result["false_reunions"] += bool(control) and not first
        events.append((key, origin, dates[origin], returns, control))
    assert union == Counter({u: len(seq) for u, seq in words.items() if seq})
    assert result["windows"] == row["pairs"]
    return result, events


def audit(held=False, verbose=False):
    data = json.loads(gzip.decompress((HERE / ("later.json.gz" if held else "earlier.json.gz")).read_bytes()))
    assert set(data) == {"0", "1", "2"}
    report = []
    for level, group in data.items():
        near = {int(u): ns for u, ns in group["near"].items()}
        reader["certify"](near)
        assert sorted(map(int, group["rows"])) == list(range(2813 if held else 2801, 2825 if held else 2813))
        totals = Counter()
        for seed, row in group["rows"].items():
            counts, events = compare(near, row, held)
            totals.update(counts)
            for event in events:
                if verbose and (event[3] or event[4]):
                    print(level, seed, event)
        print(level, dict(totals))
        report.append(totals)
    return report


if __name__ == "__main__":
    if not __debug__ or not set(sys.argv[1:]) <= {"--held", "--verbose"}:
        raise SystemExit("Enable assertions. Use --held for the second batch.")
    audit("--held" in sys.argv, "--verbose" in sys.argv)
