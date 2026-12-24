"""Two pairs of opposing repairs. All preparations run Hinge from the opening."""

from hashlib import sha256
from pathlib import Path
import json

import numpy as np

from .. import law
from ..run import targets
from ..screen import Screen
from .pairs import change_frame, ring
from .replay import flip, release, update
from .routes import observed
from .transfer import check_transfer, repeated
from .weights import check_balance, check_gain

LABELS = ((0, 3), (1, 2))
SINGLES = [1, 2, 4, 8]
INPUTS = (np.arange(16)[:, None] >> np.arange(4)) & 1


def layout(screen, rank, separated):
    parent, _ = law.tree(screen, 0, rank)
    selected = {}
    occupied = set()
    for c in np.flatnonzero(screen.ring_size == 6):
        visits = ring(screen, c, 0)
        cells = {h for h, _ in visits}
        near = cells | set(screen.across[list(cells)].ravel())
        if occupied & near:
            continue
        tree = []
        for h, k in visits:
            other = screen.homes[h, (k + 1) % 3]
            tree.append(parent[c] == other or parent[other] == c)
        for i in range(3):
            if tree[i] and tree[i + 3]:
                selected[int(c)] = ring(screen, c, i)
                occupied.update(near if separated else cells)
                break
        if len(selected) == 2:
            return selected
    raise ValueError("No second ring")


def detectors(screen, visits):
    for i, ends in ((2, (1, 3)), (5, (0, 4))):
        h = visits[i][0]
        sources = [visits[j][0] for j in ends]
        lanes = [int(np.flatnonzero(screen.across[h] == g)[0]) for g in sources]
        yield h, sources, lanes


def signs(screen, visits, blank):
    return [
        int(-np.sign(blank[h, lanes]).prod())
        for h, _, lanes in detectors(screen, visits)
    ]


def bookings(screen, selected, target, seed, rank, digest):
    opening, _, _ = law.settle_one_by_one(
        screen, law.opening(screen, seed), target, rank=rank
    )
    inputs = [None] * 4
    for (c, v), labels in zip(selected.items(), LABELS, strict=True):
        if opening[v[0]] * opening[v[3]] * target[c] == 1:
            opening = change_frame(screen, opening, [v[0][0]])
        inputs[labels[0]], inputs[labels[1]] = v[0], v[3]
    first = next(iter(selected.values()))
    wrong = change_frame(screen, opening, [first[0][0]])
    control = release(screen, wrong, target, 0, 4, rank)
    update(digest, control)
    assert len(set(signs(screen, first, control[1]))) == 1
    for bits in INPUTS:
        trial = opening
        expected = np.full(screen.n_homes, 3)
        for bit, (h, k) in zip(bits, inputs, strict=True):
            if bit:
                trial = flip(screen, trial, h, k)
                expected[[h, screen.across[h, k]]] += 1
        rows = release(screen, trial, target, 0, 4, rank)
        update(digest, rows)
        assert np.array_equal(rows[0][:, 0], expected)
        assert np.array_equal(observed(rows[1]), opening)
        yield rows


def read_means(screen, selected, means, t):
    """Only per-home averages. The singles calibrate the first mean response."""
    out = np.zeros((16, 2, 4), dtype=np.int64)
    changes = means - means[0]
    for v, labels in zip(selected.values(), LABELS, strict=True):
        branches = set()
        for h, sources, _ in detectors(screen, v):
            one, two = [changes[1 << i, 1, h] for i in labels]
            w = -one * two
            assert abs(w) == 1
            branches.add(w)
            for i, g in zip(labels, sources[::-1], strict=True):
                out[:, int(w < 0), i] = w * (
                    changes[:, t, g] - 2 * changes[:, t - 2, g]
                )
        assert branches == {-1, 1}
    return out


def read_lanes(screen, selected, packets, t):
    out = np.zeros((16, 2, 4), dtype=np.int64)
    unused = []
    changes = packets[:, t] - packets[0, t]
    for v, labels in zip(selected.values(), LABELS, strict=True):
        branches = signs(screen, v, packets[0, 1])
        assert sorted(branches) == [-1, 1]
        for (h, _, lanes), w in zip(detectors(screen, v), branches, strict=True):

            def back(k):
                return changes[:, screen.across[h, k], screen.back[h, k]]

            for i, k in zip(labels, lanes[::-1], strict=True):
                out[:, int(w < 0), i] = w * back(k)
            (other,) = set(range(3)) - set(lanes)
            unused.append(back(other))
    assert np.all(out % 3 == 0)
    return out // 3, np.stack(unused, axis=1)


def verify_differences(out, unused, second, matrices):
    count = 0
    for d in np.ndindex(3, 3, 3, 3):
        x = np.array(d) - 1
        pos, neg = (int(SINGLES @ (x == s)) for s in (1, -1))
        diff = out[pos] - out[neg]
        assert np.array_equal(diff, matrices @ x)
        power = int(x @ x)
        assert np.sum(diff**2) == 10 * power
        assert np.sum((unused[pos] - unused[neg]) ** 2) == 9 * 8 * power
        assert np.sum((second[pos] - second[neg]) ** 2) == 6 * 81 * power
        if not x[2:].any():
            assert np.all(diff[:, :2] == 2 * x[:2])
        count += 1
    return count


def measure(level, rule, seed, reverse, separated):
    screen = Screen(level)
    rank = np.arange(screen.n_corners)[::-1] if reverse else None
    selected = layout(screen, rank, separated)
    digest = sha256()
    rows = np.array(
        list(bookings(screen, selected, targets(screen, rule), seed, rank, digest))
    )
    total = rows.sum(axis=-1)
    assert np.all(total % 3 == 0)
    means = total // 3
    out, unused = read_lanes(screen, selected, rows, 2)
    matrices = out[SINGLES].transpose(1, 2, 0)
    check_transfer(matrices)
    assert np.array_equal(out, (matrices @ INPUTS.T).transpose(2, 0, 1))
    count = verify_differences(out, unused, rows[:, 2], matrices)
    errors = int(np.count_nonzero(read_means(screen, selected, means, 2) != out))
    if separated:
        assert errors == 0
        check_gain(screen, rows)
        check_balance(INPUTS, out, LABELS)
    later, _ = read_lanes(screen, selected, rows, 4)
    average = read_means(screen, selected, means, 4)
    matches = [
        sum(repeated(k, matrices) for k in data[SINGLES].transpose(1, 2, 0))
        for data in (later, average)
    ]
    return dict(
        sha256=digest.hexdigest(),
        mean_errors=errors,
        differences=count,
        repeat_matches=matches,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    report = {}
    for level in (1, 2, 3):
        screen = Screen(level)
        for reverse in (False, True):
            rank = np.arange(screen.n_corners)[::-1] if reverse else None
            for separated in (False, True):
                selected = layout(screen, rank, separated)
                key = (
                    f"{level}-"
                    + ("reverse" if reverse else "ordinary")
                    + ("-apart" if separated else "-first")
                )
                report[key] = dict(
                    rings={str(c): [h for h, _ in v] for c, v in selected.items()},
                    trials={
                        f"{rule}-{seed}": measure(level, rule, seed, reverse, separated)
                        for rule in ("hinge", "flat")
                        for seed in (611003, 901279)
                    },
                )
    return report


if __name__ == "__main__":
    report = collect()
    assert report == json.loads(Path(__file__).with_name("blocks.json").read_text())
    for name, row in report.items():
        print(name, [v["mean_errors"] for v in row["trials"].values()])
