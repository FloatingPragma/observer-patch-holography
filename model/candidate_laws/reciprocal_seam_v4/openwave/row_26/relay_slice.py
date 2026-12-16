"""Use local echo clocks to read compatible cuts of the original release."""

import json
from pathlib import Path

import numpy as np
from . import wide_push as w
from . import priority_echo as echo

OUT = Path(__file__).with_suffix(".json")


def local_checkpoint(s, offsets, phase=1):
    """2T in half-write units. Count terminal writes separately, with waits."""
    return (30 + phase + 10 * s - np.asarray(offsets)) // 2


def active(counts, calendar):
    """Events on each end up to its chosen local appointment."""
    ranks = np.array(
        [
            next(t for t, g in enumerate(calendar, 1) if i in g)
            for i in range(len(counts) - 1)
        ]
    )
    return tuple(
        (end - ranks) // len(calendar) + 1 for end in (counts[:-1], counts[1:])
    )


def words(layers, n):
    return [[k for g in layers for k in g if k in (i - 1, i)] for i in range(n)]


def scheduling(clock):
    b = np.array(clock["offset_twice"])
    d = np.array(clock["wait_right"])
    n = len(b)
    calendar, prefix = w.calendar()
    onset = local_checkpoint(0, b)
    left, right = active(onset, calendar)
    assert min(onset) > 0 and np.array_equal(left, right)
    # The phase offset of the first cut is recovered up to a whole sweep.
    # Check each participant's exact order, not only the counts of edges.
    ref = words(prefix, n)
    for i, history in enumerate(ref):
        raw = [k for t in range(onset[i]) for k in calendar[t % 5] if k in (i - 1, i)]
        assert history == raw
    split = []
    for p in range(10):
        a, z = active(local_checkpoint(0, b, p), calendar)
        split.append(int(np.count_nonzero(a != z)))
    pfx = np.bincount(sum(prefix, []), minlength=n - 1)
    assert np.array_equal(pfx, left)
    for s in range(w.STOP + 1):
        for h in (0, 5):
            a, z = active(local_checkpoint(s, b, 1 + h), calendar)
            assert np.array_equal(a, z)
            assert np.array_equal(a, pfx + s + (np.arange(n - 1) % 2 == 0) * (h == 5))
    for t, g in enumerate(calendar, 1):
        for i in g:
            start = 2 * t + b[i] - d[i]
            assert (start - 1 - 5 * i) % 10 == 0
            assert (
                start < 2 * t + b[i] < start + 5
                and start < 2 * t + b[i + 1] < start + 5
            )
    return dict(
        first_counts=onset.tolist(),
        prefix_visits=pfx.tolist(),
        split_contacts_by_phase=split,
        checked_cuts=2 * (w.STOP + 1),
        final_min=int(min(onset) + 5 * w.STOP),
        final_max=int(max(onset) + 5 * w.STOP),
    )


def profile(saved, clock):
    r = np.array(clock["length_twice"], float)
    r /= r[-1]
    b = float(np.linalg.norm(w.incoming()) ** 2)
    pair = w.prepare(saved["cells"], saved["phase"])
    n = len(r)
    turns = [tuple(range(i, n - 1, 2)) for i in (0, 1)]
    shift = []
    for s in range(w.STOP + 1):
        law = w.delta(pair, b)
        assert abs(law @ np.arange(n) - saved["aligned"][s]) < 1e-11
        shift.append(float(law @ r))
        if s < w.STOP:
            for t in turns:
                pair = w.apply(pair, t)
    tails = np.cumsum(law[::-1])[::-1][1:]
    # Subtract any common share of the local pre-service waits,
    # leaving at least one write in either direction. Normalize afterwards.
    upper = np.diff(np.asarray(clock["length_twice"])) / 2
    num = float(np.sum(np.minimum(tails, tails * upper)))
    return dict(
        phase=saved["phase"],
        cells=saved["cells"],
        shifts=shift,
        at_41=shift[42] - 2 * shift[41] + shift[40],
        minimum_tail=float(tails.min()),
        band_min=float(tails[64:81].min()),
        mean_numerator_floor=num,
        full_length_ceiling=float(sum(upper)),
        uniform_clock=float(law @ np.arange(n) / (n - 1)),
        distribution_change=law.tolist(),
    )


def wrong_stops(clock):
    """One lower on blank. Compare staggered frequencies on fresh copies."""
    b = np.array(clock["offset_twice"])
    calendar, prefix = w.calendar()
    v, _ = w.prepare(22, 1)
    for g in reversed(prefix):
        v = w.gate(len(v), tuple(g))[0].conj() @ v
    counts = np.array([local_checkpoint(44, b, p) for p in (-1, 0, 1, 2)])
    freq = np.zeros(counts.shape)
    for t in range(1, int(counts.max()) + 1):
        v = w.gate(len(v), tuple(calendar[(t - 1) % len(calendar)]))[0] @ v
        freq += (counts == t) * abs(v) ** 2
    return dict(doubled_cuts=[469, 470, 471, 472], sums=freq.sum(axis=1).tolist())


def report():
    raw = json.loads(echo.OUT.read_text())
    wide = json.loads(w.OUT.read_text())
    assert all(raw[k] == wide[k] for k in ("archive", "manifest", "seed", "release"))
    clock = raw["with_departures"]
    return dict(
        release=raw["release"],
        level=4,
        manifest=raw["manifest"],
        archive=raw["archive"],
        clock=scheduling(clock),
        control=wrong_stops(clock),
        profiles=[profile(r, clock) for r in wide["trials"]],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
