"""Construct dates for the marked guides with a common transit and waiting law."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "read.py"))
RELAY = SOURCE["relay"]
METER = SOURCE["m"]
CLOCK = run_path(str(METER["TRAIN"] / "on_ticket/phase_window/read.py"))


def archive():
    labelled = SOURCE["load"](HERE.parent / "labels.json.gz")
    phase = SOURCE["load"](HERE.parents[2] / "phase.json.gz")
    surveys = {
        f"{sense}/{key}": bids
        for sense, file in (
            (1, METER["TRAIN"] / "echo/aperture/common.json.gz"),
            (-1, HERE.parents[1] / "held.json.gz"),
        )
        for key, bids in SOURCE["load"](file).items()
    }
    assert labelled.keys() == surveys.keys() and len(surveys) == 16
    for key, row in labelled.items():
        path = RELAY["L"]["R"]["free_path"](phase[key]["bare"], 1950)
        assert path[0] == path[-1] == 1950 and len(set(path)) == len(path) - 1
        records, receipts = RELAY["L"]["signed"](row["3"], False)
        words = {
            u: [v if sense == "out" else -v for sense, v, _ in book]
            for u, book in records.items()
        }
        sequence, predecessors = CLOCK["order"](words)
        receivers = {}
        for u in path[:-1]:
            (pilot,) = set(RELAY["P"]["peers"](u)) - set(path)
            indices = [i for i, d in enumerate(words[u]) if d == -pilot]
            assert len(indices) == 36
            receivers[u] = indices
        legs = []
        for u, v, square in zip(
            path[:-1], path[1:], METER["squares"](surveys[key], path), strict=True
        ):
            (j,) = [i for i, d in enumerate(words[v]) if d == -u]
            a = receipts[v, j]
            assert a[0] == u and words[u][a[1]] == v
            legs.append((a, (v, j), METER["root"](square)))
        yield key, sequence, predecessors, receivers, legs


def science(legs, gain, wait):
    """Use intervals to enclose exact g times each square root independently."""
    lo = hi = Q(0)
    pins = {}
    for issue, receipt, (near, far) in legs:
        pins[issue] = lo, hi
        lo += gain * near
        hi += gain * far
        pins[receipt] = lo, hi
        lo += wait
        hi += wait
    assert len(pins) == 2 * len(legs)
    return pins


def phases(pins, receivers, period):
    bounds = {}
    for u, indices in receivers.items():
        lower, upper = [], []
        for (home, i), (lo, hi) in pins.items():
            if home == u:
                assert i not in indices
                n = sum(j < i for j in indices)
                assert 0 < n < len(indices)
                lower.append(hi - (n + 1) * period)
                upper.append(lo - n * period)
        assert len(lower) == 2
        bounds[u] = max(lower), min(upper)
    return bounds


def verify_order(sequence, predecessors, pins):
    # Exact anchors lie inside their enclosures. Positive slack permits a
    # strictly increasing interpolation on every remaining finite path.
    earlier = {}
    for e in sequence:
        previous = [earlier[p] for p in predecessors[e] if earlier[p] is not None]
        latest = max(previous, default=None)
        if e in pins:
            lo, hi = pins[e]
            assert latest is None or latest < lo, (e, latest, lo)
            latest = hi
        earlier[e] = latest


def compare(gain, period, wait, archive_rows, shared=False):
    rows = []
    common = {}
    for key, sequence, pred, receivers, legs in archive_rows:
        pins = science(legs, gain, wait)
        bounds = phases(pins, receivers, period)
        assert all(lo < hi for lo, hi in bounds.values()), key
        for u, (lo, hi) in bounds.items():
            a, b = common.get(u, (lo, hi))
            common[u] = max(a, lo), min(b, hi)
        rows.append((sequence, pred, receivers, pins, bounds))
    if shared and any(lo >= hi for lo, hi in common.values()):
        return False
    for seq, pred, receivers, pins, bounds in rows:
        for u, indices in receivers.items():
            a, b = (common if shared else bounds)[u]
            phase = (a + b) / 2
            for n, i in enumerate(indices, 1):
                date = n * period + phase
                pins[u, i] = date, date
        verify_order(seq, pred, pins)
    return True


def check():
    rows = list(archive())
    for gain in (Q(1, 200), Q(1, 400)):
        for period, wait in (
            (Q(1), Q(49, 100)),
            (Q(1, 2), Q(1, 4)),
            (Q(3, 4), Q(3, 8)),
        ):
            assert compare(gain, period, wait, rows)
            print(
                "Guide period",
                period,
                "wait",
                wait,
                "gain",
                gain,
                "fixed receiver phases across all preparations",
                compare(gain, period, wait, rows, True),
            )
    print(
        sum(len(seq) for _, seq, *_ in rows),
        "dated entries on 16 complete guide records",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
