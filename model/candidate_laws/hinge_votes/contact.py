"""Cross-contact event matching with the two clock inputs kept off that contact."""

from random import Random
from flint import fmpq as Q
import numpy as np
import json
from ..hinge import law
from ..hinge.screen import Screen
from . import kernel, prepare
from ..hinge_ratio.kernel import scatter
from . import reader, trial


def clock(samples, high, seed):
    """Only two signed lane sums, or two columns of corner differences."""
    read, d = (reader.high, 21) if high else (reader.low, 24)
    if high:
        b = -np.sign(np.sign(samples[0]).astype(int).sum(axis=0))
        u = samples[0][:, 0] * int(b[0])
        second = (u @ samples[1]) / 6
    else:
        b = np.sign(samples[0]).astype(int)
        second = samples[1] / 7
    if set(b) != {1, -1}:
        return None
    # Second coefficient along u is 1 - 2*a*b/5.
    repeat = 5 * (1 - second[0]) * int(b[0]) / 2
    if abs(repeat) != 1 or 5 * (1 - second[1]) * int(b[1]) != 2 * repeat:
        raise ValueError("Inconsistent missing sign")
    j = int(b[1] == repeat)
    series = samples[..., [0, 1, j]]
    first = series[0]
    _, scale = reader.calibrate(read, d, series[:2], len(series))
    rng = Random(seed)
    order = list(range(2, len(series)))
    rng.shuffle(order)
    out = [1, 2] + [None] * (len(series) - 2)
    for i in order:
        probe = trial.quantize(series[i] * Q(rng.randrange(100, 201), 100))
        hits = reader.lookup(read, d, first, scale, probe, Q(1, 131072))
        if len(hits) != 1:
            raise ValueError("Ambiguous clock position")
        out[i] = hits[0]
    return out


def send(words, contact, peer):
    """Recreate replies at one home from its own incoming history."""
    first = words[0]
    q = abs(first[:, 0])
    if sorted(q) != [2, 2, 3] or np.any(abs(first) != q[:, None]):
        raise ValueError("Launch does not match the disk")
    # At the first group each launch row has just been routed.
    hold = np.column_stack([-np.roll(q, -1), np.roll(q, 1)])
    sign = -int(np.sign(first[0, contact]))
    cross = (contact + peer + 1 - np.arange(3)) % 3
    for current in words:
        y = np.array(
            scatter(np.column_stack([current, hold]), 5 * int(q @ q)), dtype=object
        )
        yield sign * y[cross, contact]
        hold = np.column_stack([-np.roll(y[:, 4], -1), np.roll(y[:, 3], 1)])


def match(sent, received):
    """Only content, including boundary words without a partner in the window."""
    left = {}
    right = {}
    for book, index in ((sent, left), (received, right)):
        for tag, z in book:
            if tag in index:
                raise ValueError("Nonunique comparison")
            index[tag] = z
    return {left[tag]: right[tag] for tag in left.keys() & right.keys()}


def failures(pairs):
    (a, b), (c, d), *rest = sorted(pairs.items())
    if c <= a or d <= b:
        raise ValueError("Nonpositive clock transfer")
    return [x for x, y in rest if (y - b) * (c - a) != (x - a) * (d - b)]


def compare(x, y, j, k, left, right, seed):
    sent = list(zip(send(x, j, k), left, strict=True))
    received = list(zip(y[:, :, k], right, strict=True))
    rng = Random(seed)
    rng.shuffle(sent)
    rng.shuffle(received)

    def transform(book, f):
        return [(tuple(f(tag)), t) for tag, t in book]

    original = match(transform(sent, tuple), transform(received, tuple))
    pairs = match(transform(sent, trial.quantize), transform(received, trial.quantize))
    if pairs != original or len(pairs) != min(len(x), len(y) - 1) or failures(pairs):
        raise ValueError("Incomplete or inconsistent contact")
    if len(pairs) >= 4:
        corrupted = pairs.copy()
        p, q = sorted(pairs)[-2:]
        corrupted[p], corrupted[q] = pairs[q], pairs[p]
        if failures(corrupted) != [p, q]:
            raise ValueError("Missed exchanged clock readings")
    # Discard everything except the sign of one word.
    try:
        match(
            transform(sent, lambda row: np.sign(row[:1])),
            transform(received, lambda row: np.sign(row[:1])),
        )
    except ValueError:
        return pairs
    raise ValueError("Signs unexpectedly identified transmissions")


def channel(x, y, j, k, seed):
    u = np.delete(x, j, axis=2)
    v = np.delete(y, k, axis=2)
    left = clock(np.stack([reader.total(row) for row in u]), False, seed)
    right = clock(np.stack([reader.contrast(row) for row in v]), True, seed + 1)
    if left is None or right is None:
        return dict(missing=[left is None, right is None])
    return exchange(x, y, j, k, left, right, seed)


def delay_witness(forward, backward):
    """Two assignments to the same ordered records, both with reciprocal transit."""
    for dwell, remote, travel in (
        (Q(1, 4), Q(1, 4), Q(3, 4)),
        (Q(1, 2), Q(1, 4), Q(5, 8)),
    ):
        for sends, p, q in ((forward, dwell, remote), (backward, remote, dwell)):
            for position, reading in sends.items():
                source = position - p / 2
                received = reading - q / 2
                if source + p + travel != received:
                    raise ValueError("Alternative timing failed a measured transfer")
        if 2 * travel + dwell + remote != 2:
            raise ValueError("Different return interval")


def exchange(x, y, j, k, left, right, seed):
    fw = compare(x, y, j, k, left, right, seed + 2)
    bw = compare(y, x, k, j, right, left, seed + 3)
    delay_witness(fw, bw)
    turns = [bw[b] - a for a, b in fw.items() if b in bw]
    if set(turns) != {2} or len(turns) != len(fw):
        raise ValueError("Missing or variable return")

    def record(pairs):
        return dict(
            anchors=[list(pair) for pair in sorted(pairs.items())[:2]],
            later=len(pairs) - 2,
        )

    return dict(
        outward=record(fw), inward=record(bw), returns=len(turns), interval=turns[0]
    )


def experiment(level, colour, fresh=0, measure=channel):
    s = Screen(level)
    seed = 14130409 + fresh if fresh else 14130337 + level
    centre, n = ((15, 5), (63, 10), (192, 16))[level - 2]
    turn = fresh - 1 if fresh else level - 2
    pilot, sha, _ = kernel.release(s, law.opening(s, seed), 1)
    _, op = prepare.prepare_disk(s, pilot[0], centre, n, turn, colour)
    data, trace, error = kernel.release(s, op, n)
    x = trial.grid(data[:, centre], error)
    contacts = []
    for j, h in enumerate(s.across[centre]):
        k = int(s.back[centre, j])
        y = trial.grid(data[:-1, h], error)
        report = measure(x, y, j, k, seed + 10 * j)
        contacts.append(dict(neighbour=int(h), **report))
    return dict(
        level=level,
        seed=seed,
        centre=centre,
        colour=colour,
        turn=turn,
        pilot=sha,
        sha256=trace,
        contacts=contacts,
    )


def survey():
    return [experiment(2, c) for c in range(3)] + [
        experiment(3, 0),
        experiment(4, 0),
        experiment(4, 2, 1),
    ]


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
