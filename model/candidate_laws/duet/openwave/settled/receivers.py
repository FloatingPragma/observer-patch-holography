"""Read the endpoint prices and observer 7's local tape on two distinct panels."""

from collections import Counter
from hashlib import sha256
import gzip
import json
from pathlib import Path

from model.candidate_laws.duet.openwave.writer import paths

from . import terminal, free

RECEIPT = Path(__file__).with_suffix(".json")


def stamps(rows, compressed):
    tape = [[] for _ in range(20)]
    count = 0
    waits = 0
    ready = 0
    for r in rows:
        if compressed:
            homes, word, versions, ticks = r[1], r[4], r[5], r[6]
            masks = bytes.fromhex(word)
        else:
            homes, versions, ticks, mask = r[4:8]
            masks = [mask]
        full = (1 << len(homes)) - 1
        assert len(homes) == len(versions) == len(ticks) and len(set(homes)) == len(
            homes
        )
        assert all(0 <= k < full for k in masks[:-1])
        assert 0 <= masks[-1] <= full
        assert (masks[-1] == full) == (r[-1] != "waiting")
        count += len(masks)
        waits += len(masks) - (masks[-1] == full)
        for k, i in enumerate(homes):
            yes = sum(v >> k & 1 for v in masks)
            tape[i].append((versions[k], ticks[k], len(masks), yes))
            ready += yes
    for journal in tape:
        n = t = 0
        for version, tick, k, yes in sorted(journal):
            n += k
            t += yes
            assert version == n and tick == t
    return Counter(questions=count, waits=waits, ready=ready)


def endpoints(records):
    # Only the marked departures and arrivals, in either file order.
    x, y = terminal.X, terminal.Y
    (start,) = [r for r in records if x in r[1]]
    (end,) = [r for r in records if y in r[1]]
    assert end[-1] == "strict"
    return start[7][start[1].index(x)] - end[8][end[1].index(y)]


def comparison():
    raw = gzip.decompress(terminal.ARCHIVE.read_bytes())
    trials = json.loads(raw)
    totals = Counter()
    reports = []
    assert len(trials) == 2 * len(terminal.selected())
    for i, (writer, path) in enumerate(terminal.selected()):
        readings = []
        for k in (0, 1):
            rows = trials[2 * i + k]
            totals.update(stamps(rows[::-1], True))
            assert all(set(r[1]) & set(q[1]) for r, q in zip(rows, rows[1:]))
            for stage in ("before", "after"):
                faces = [r for r in rows if r[0] == stage][-12:]
                assert {r[2] for r in faces} == set(range(12))
                assert all(r[-1] == "stable" for r in faces)
            moves = [r for r in rows if r[0] == "probe"]
            assert [r[1] for r in moves] == [sorted(e) for e in zip(path, path[1:])]
            for h, (a, b) in enumerate(zip(path, path[1:])):
                assert moves[h][3] == int((a < b) == bool(k))
            readings.append(endpoints(moves[::-1]))
        # The forecast uses the writing only after both prices have been read.
        source = (2, 1, 0) if writer == (2, 3, 4, 0) else writer
        predicted = sum(
            paths.field(source).get(e, 0) * t for e, t in paths.field(path).items()
        )
        assert readings[0] + readings[1] == 2 * (len(path) - 3)
        assert readings[0] - readings[1] == 4 * predicted
        reports.append(
            dict(
                writer=list(writer),
                path=list(path),
                debits=readings,
                contrast=predicted,
            )
        )
    return dict(
        sha256=sha256(raw).hexdigest(),
        histories=len(trials),
        totals=dict(totals),
        trials=reports,
    )


def seven(rows, sign):
    # Withhold all earlier preparations, face 0, edge writing and writer labels.
    # At 7 the offer, the local response and the party from which the traveller
    # arrived identify a movement, including the comparison refused at the floor.
    ordered = sorted(rows, key=lambda r: r[5][r[4].index(7)])
    first = None
    counts = Counter()
    for j, row in enumerate(ordered):
        _, kind, index, choice, homes, _, _, mask, _, _, _, outcome = row
        if mask != (1 << len(homes)) - 1:
            continue
        if kind == "face" and index == 10 and first is None:
            first = outcome
            assert first in ("stable", "released")
            counts[first] += 1
        if kind != "load":
            continue
        a, b = homes
        if choice != int((a == 7) == (sign < 0)):
            continue
        assert outcome in ("insufficient_reserve", "odd")
        if first is not None and b == 17:
            counts[
                "refused" if outcome == "insufficient_reserve" else "moved_to_17"
            ] += 1
            assert j + 1 == len(ordered)
            return counts
        if outcome == "odd":
            counts["left_before" if first is None else "other_exit"] += 1
            assert j + 1 == len(ordered)
            return counts
    raise AssertionError("Missing end of local observation")


def release():
    raw = gzip.decompress(free.ARCHIVE.read_bytes())
    trials = json.loads(raw)
    totals = Counter()
    panels = {}
    for (s, t, i), rows in zip(free.keys(), trials, strict=True):
        totals.update(stamps(rows[::-1], False))
        local = [r for r in reversed(rows) if r[0] == "free" and 7 in r[4]]
        read = seven(local, t)
        assert read["stable"] + read["released"] + read["left_before"] == 1
        assert read["refused"] <= read["stable"]
        if s * t >= 0:
            assert read["stable"] == 0
        group = panels.setdefault(f"{s},{t}", Counter())
        group.update(read)
    assert len(trials) == 6 * free.RUNS
    assert all(v["refused"] > 0 for s, v in panels.items() if s in ("1,-1", "-1,1"))
    return dict(
        sha256=sha256(raw).hexdigest(),
        histories=len(trials),
        totals=dict(totals),
        groups={k: dict(v) for k, v in panels.items()},
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    return dict(endpoint=comparison(), free=release())


def verify():
    data = collect()
    if data != json.loads(RECEIPT.read_text()):
        raise ValueError("Duet receiver records changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
