"""Two disjoint groups read the funding enclosed by their own contacts."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
star = run_path(str(HERE / "star.py"))
FILE = HERE / "outside.json.gz"
SETTINGS = [(g, 0) for g in (0, 1, 2, 3, 6, 9, 12)] + [(3, 3), (0, 6)]


def boundaries(near):
    distance = star["rule"]["radii"](near)
    assert all(-1 not in near[h] for h in distance if distance[h] < 5)
    middle = min(h for h in distance if distance[h] == 3)
    panels = []
    for r in (2, 5):
        inside = {h for h in distance if distance[h] < r}
        panel = {}
        for h in sorted(distance):
            if distance[h] == r:
                adjacent = sorted(v for v in near[h] if v >= 0)
                paid = [i for i, v in enumerate(near[h]) if v in inside]
                received = [3 + i for i, v in enumerate(adjacent) if v in inside]
                assert paid and len(paid) == len(received)
                panel[h] = paid, received
        panels.append((len(inside), panel))
    assert not panels[0][1].keys() & panels[1][1].keys()
    return middle, panels


def reports(bank, panel):
    import numpy as np
    records = {}
    counts = {}
    for h, (paid, received) in panel.items():
        slots = bank.words(h) & 7
        freq = np.bincount(slots, minlength=6)
        c = int(sum(freq[3:]))
        incoming = int(sum(freq[i] for i in received))
        first = int(slots[np.argmax(slots < 3)])
        records[str(h)] = c, incoming, first
        counts[str(h)] = int(sum(freq[i] for i in paid))
    return records, counts


def read(inside, panel, records):
    result = -3 * inside
    inferred = {}
    assert set(map(int, records)) == panel.keys()
    for h, (sides, _) in panel.items():
        credits, from_inside, first = records[str(h)]
        assert 0 <= first < 3 and 0 <= from_inside <= credits
        cycles, tail = divmod(credits + 3, 3)
        inward = sum(cycles + ((s - first) % 3 < tail) for s in sides)
        inferred[str(h)] = inward
        result += from_inside - inward
    return result, inferred


def acquire(level, seed, reverse):
    from continuation import reserve, advance_reserved
    root = star["rule"]["trigger"](level, seed, reverse)
    a = root.a
    near = {h: [int(v) if v != a.sink else -1 for v in a.near[h]]
            for h in range(a.sink) if a.active[h]}
    near = {h: near[h] for h in star["rule"]["radii"](near)}
    middle, panels = boundaries(near)
    exposures = []
    for g, k in SETTINGS:
        grants = [0] * g + [middle] * k
        trial = reserve(root, grants)
        advance_reserved(trial, grants, reverse=reverse)
        assert trial.settled
        exposures.append([reports(trial, panel) for _, panel in panels])
        del trial
    return dict(near=near, exposures=exposures)


def run():
    data = {}
    for level, seed in star["CASES"]:
        row = acquire(level, seed, False)
        assert row == acquire(level, seed, True)
        data[f"{level}/{seed}"] = row
    return data


def audit():
    raw = gzip.decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == "e74176b80b887de6a96d500a4e2aaa676de90d31dde6288e1421ccbce4ddda60"
    data = json.loads(raw)
    assert set(data) == {f"{level}/{s}" for level, s in star["CASES"]}
    total = Counter()
    for case, row in data.items():
        near = {int(h): ns for h, ns in row["near"].items()}
        middle, panels = boundaries(near)
        for exposure, (g, k) in zip(row["exposures"], SETTINGS, strict=True):
            answers = []
            for (inside, panel), (reported, observed) in zip(panels, exposure, strict=True):
                value, inferred = read(inside, panel, reported)
                assert inferred == observed
                answers.append(value)
                total["reports"] += len(reported)
            assert answers == [g, g + k]
            total["control" if k else "central"] += 1
        if case == "202/7490":
            print(middle, [(inside, list(panel)) for inside, panel in panels])
    print(dict(total))
    return total


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Enable assertions.")
    if sys.argv[1:]:
        sys.path.insert(0, str(HERE.parents[2]))
        raw = json.dumps(run(), separators=(",", ":")).encode()
        print(len(raw), sha256(raw).hexdigest())
        if sys.argv[1:] == ["--record"]:
            with FILE.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(FILE.read_bytes()) == raw
    if sys.argv[1:] != ["--record"]:
        audit()
