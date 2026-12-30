"""Interrupt the native run only for a blind comparison of the last two excesses."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
check = run_path(str(HERE / "meetings.py"))
tracking = run_path(str(HERE / "tracks.py"))
ARCHIVE = HERE / "live.json.gz"
SEEDS = range(2901, 2965)


def predict(near, sample):
    start = sample["doors"]
    door = dict(zip(sorted(near), map(int, start), strict=True))
    dates = dict(zip(sorted(near), sample["clocks"], strict=True))
    locations = sample["pair"]
    inlet = {u: sorted((v for v in ns if v >= 0), reverse=sample["reverse"]) for u, ns in near.items()}
    path, meetings = check["propagate"](near, inlet, locations, door, dates)
    independent = (check["independent"](near, locations, door) if locations[0] != locations[1]
                   else check["separate"](near, locations[0], door))
    return path, meetings, independent


def frozen(estimate):
    return sha256(json.dumps(estimate, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def acquire(level, seed, reverse, backwards):
    from engine import Settlement, prepare
    import numpy as np

    opening = prepare(level, seed=seed, reverse_priority=reverse)
    bank = Settlement(opening)
    active = np.flatnonzero(opening.active)
    near = {int(u): [int(v) if v != opening.sink else -1 for v in opening.near[u]] for u in active}
    while True:
        bank.advance(limit=1, reverse=backwards)
        # Each of these counters advances on one visible journal entry.
        unpaid = (3 + bank.credit - bank.debit)[active]
        n = unpaid.sum()
        if n <= 2:
            break
    if n < 2:
        bank.advance(reverse=backwards)
        assert bank.settled
        return near, {"miss": "skipped"}
    positions, clocks, doors, cut = [], [], [], {}
    for u in near:
        tape = bank.words(u)
        cut[u] = len(tape)
        received = int(((tape & 7) >= 3).sum())
        due = 3 + 2 * received - len(tape)
        assert due >= 0
        positions.extend([u] * due)
        clocks.append(received)
        doors.append(str((int(next(k & 7 for k in reversed(tape) if k & 7 < 3)) + 1) % 3))
    assert len(positions) == 2
    if positions[0] % 2 != positions[1] % 2:
        bank.advance(reverse=backwards)
        assert bank.settled
        return near, {"miss": "different lanes"}
    # Everything in the comparison below is known before continuing.
    sample = dict(pair=positions, doors="".join(doors), clocks=clocks, reverse=reverse)
    estimate = predict(near, sample)
    sample["forecast"] = frozen(estimate)
    bank.advance(reverse=backwards)
    assert bank.settled
    sample["flow"] = {str(u): bank.words(u)[cut[u]:].tobytes().hex() for u in near if len(bank.words(u)) > cut[u]}
    sample["end"] = "".join(str((int(next(k & 7 for k in reversed(bank.words(u)) if k & 7 < 3)) + 1) % 3)
                            for u in near)
    return near, sample


def run():
    data = {}
    for level in (1, 2):
        group = {}
        for seed in (*SEEDS, *((2815,) if level == 2 else ())):
            rev = seed % 2 == 0 or seed == 2815
            near, row = acquire(level, seed, rev, seed % 4 >= 2)
            normalized = {str(u): ns for u, ns in near.items()}
            assert group.setdefault("near", normalized) == normalized
            group.setdefault("rows", {})[str(seed)] = row
            if seed % 16 == 4 or seed == 2815:
                print(level, seed, "settled", flush=True)
        data[str(level)] = group
    return data


def audit(data):
    assert set(data) == {"1", "2"}
    result = []
    for level, group in data.items():
        near = {int(u): ns for u, ns in group["near"].items()}
        check["reader"]["certify"](near)
        assert set(map(int, group["rows"])) == set(SEEDS) | ({2815} if level == "2" else set())
        totals = Counter()
        span = tracking["ranges"](near)
        for key, row in group["rows"].items():
            seed = int(key)
            if "miss" in row:
                if seed == 2815:
                    print("Prior control", row)
                else:
                    totals[row["miss"]] += 1
                continue
            assert row["reverse"] == (seed % 2 == 0 or seed == 2815)
            inputs = {k: row[k] for k in ("doors", "pair", "clocks", "reverse")}
            forecast = predict(near, inputs)
            assert frozen(forecast) == row["forecast"]
            slots, meetings, other = forecast
            actual = {int(u): [k & 7 for k in bytes.fromhex(w)] for u, w in row["flow"].items()}
            assert slots == actual
            assert set(actual) <= set(near)
            check["reader"]["compare"](near, row["doors"], row["end"], row["flow"], row["reverse"], row["pair"])
            observed = tracking["tracks"](near, row)
            assert [event for event, _, _ in observed] == meetings
            first = (meetings[0][0], *meetings[0][2:]) if meetings else None
            if seed == 2815:
                print("Prior control", row["pair"], meetings, other)
                continue
            totals["runs"] += 1
            totals["visits"] += len(actual)
            totals["entries"] += sum(map(len, actual.values()))
            totals["together"] += row["pair"][0] == row["pair"][1]
            totals["with_meeting"] += bool(meetings)
            totals["meetings"] += len(meetings)
            if len(observed) > 1:
                totals["repeated"] += 1
                for _, left, right in observed[1:]:
                    width = span(left, right)
                    totals["max_span"] = max(totals["max_span"], width)
                    totals["min_span"] = min(totals.get("min_span", width), width)
            totals["same_first"] += bool(first) and first == other
            totals["false"] += first is None and other is not None
            totals["neither"] += first is None and other is None
            if len(meetings) > 1:
                print(level, seed, row["pair"], meetings, other)
        print(level, dict(totals))
        result.append(totals)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Enable assertions. Use --native for replay.")
    if sys.argv[1:]:
        sys.path.insert(0, str(HERE.parents[2]))
        data = run()
        if sys.argv[1:] == ["--record"] and not ARCHIVE.exists():
            with ARCHIVE.open("xb") as f:
                f.write(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))
        assert data == json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    audit(json.loads(gzip.decompress(ARCHIVE.read_bytes())))
