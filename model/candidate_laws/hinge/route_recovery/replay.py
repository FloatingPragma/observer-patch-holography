"""Replay the two existing Hinge rules. The reader receives only local batches."""

from hashlib import sha256
from pathlib import Path
import json

import numpy as np

from .. import law
from ..run import targets
from ..screen import Screen
from .routes import expand, from_means, observed, predict, recover, routes, split_signs


def release(screen, opening, target, root, rounds, rank=None):
    """Controller only. No injected impulses or modified packet rule."""
    settled, _, counts = law.settle_one_by_one(screen, opening, target, root, rank)
    wiring = law.wiring(screen, settled)
    batch = law.start(screen, counts)
    rows = [batch]
    words = batch.ravel().tolist()
    for _ in range(rounds):
        words = law.step_one_by_one(*wiring, words)
        rows.append(np.asarray(words, dtype=np.int64).reshape(-1, 3))
    return rows


def update(digest, rows):
    for row in rows:
        digest.update(np.asarray(row, dtype="<i8").tobytes())


def erased_tree(old, table, target, root):
    # Missing on both routes in both directions. No retained reverse copy.
    parent, _ = law.tree(old, root)
    leaves = np.flatnonzero(parent >= 0)
    h, k = old.slot(leaves, parent[leaves])
    partial = table.copy()
    partial[h, k] = 0
    partial[old.across[h, k], old.back[h, k]] = 0
    return recover(old, partial, target)


def check_level(old, fine, rule):
    target = targets(fine, rule)
    digest = sha256()
    checks = erased = entries = 0
    for seed in (321, 881, 723581):
        for root, rank in (
            (0, None),
            (fine.n_corners - 1, np.arange(fine.n_corners)[::-1]),
        ):
            rows = release(fine, law.opening(fine, seed), target, root, 6, rank)
            update(digest, rows)
            counts = rows[0][:, 0]
            inferred = from_means(fine, counts, rows[1].sum(axis=1) // 3, target)
            assert np.array_equal(inferred, observed(rows[1]))
            a, b, stem = split_signs(fine, inferred)
            checks += old.n_sides
            assert np.array_equal(a, b if rule == "flat" else -b)
            assert np.array_equal(a[old.across, old.back], -b)
            assert np.array_equal(law.votes(old, a), targets(old, rule))
            if rule == "flat":
                candidate = erased_tree(
                    old, a, targets(old, rule), min(root, old.n_corners - 1)
                )
                erased += old.n_corners - 1
                signs = expand(fine, candidate, stem)
                assert np.array_equal(signs, observed(rows[1]))
                batch = rows[0]
                for i in range(1, len(rows)):
                    batch = predict(fine, signs, batch)
                    assert np.array_equal(batch, rows[i])
                    if i > 1:
                        entries += batch.size
                # No use of a separately run coarser history here.
                reduced = candidate
                screen = old
                while screen.level:
                    parent = Screen(screen.level - 1)
                    # Current table is an outgoing sign field, not a new wave.
                    reduced, other, _ = split_signs(screen, reduced)
                    assert np.array_equal(reduced, other)
                    assert np.array_equal(
                        law.votes(parent, reduced), targets(parent, rule)
                    )
                    screen = parent
    return dict(
        sides=checks, erased=erased, later_words=entries, sha256=digest.hexdigest()
    )


def forecast(old, fine, source, calibration):
    """For each immediate neighbour, predict the third batch change in all lanes."""
    a, b, _ = routes(fine, calibration)
    expected = {}
    for k in range(3):
        receiver = 4 * int(old.across[source, k]) + 3
        packet = np.zeros(3, dtype=np.int64)
        for corner, value in ((k, a[source, k]), ((k + 1) % 3, b[source, k])):
            label = old.homes[source, corner]
            (child,) = np.nonzero(
                (fine.homes[:, 0] == label)
                & (np.arange(fine.n_homes) // 4 == receiver // 4)
            )
            (via,) = child
            (lane,) = np.flatnonzero(fine.across[receiver] == via)
            packet[lane] = -12 * int(value)
        expected[receiver] = packet
    return expected


def flip(screen, initial, h, k):
    changed = initial.copy()
    changed[h, k] *= -1
    changed[screen.across[h, k], screen.back[h, k]] *= -1
    return changed


def probe(old, fine, rule):
    """Use one changed opening link. The extra count has a second endpoint."""
    target = targets(fine, rule)
    baseline, _, _ = law.settle_one_by_one(fine, law.opening(fine, 321), target)
    digest = sha256()
    count = 0
    for source in range(old.n_homes):
        centre = 4 * source + 3
        side = source % 3
        root = int(fine.homes[centre, side])
        control = release(fine, baseline, target, root, 3)
        expected = forecast(old, fine, source, control[1])
        changed = flip(fine, baseline, centre, side)
        actual = release(fine, changed, target, root, 3)
        update(digest, control)
        update(digest, actual)
        difference = actual[0][:, 0] - control[0][:, 0]
        assert sorted(np.flatnonzero(difference)) == sorted(
            [centre, fine.across[centre, side]]
        )
        assert difference.sum() == 2
        assert np.array_equal(observed(actual[1]), observed(control[1]))
        for receiver, words in expected.items():
            got = actual[3][receiver] - control[3][receiver]
            assert np.array_equal(got, words)
            assert abs(int(got.sum())) == (24 if rule == "flat" else 0)
            count += 1
    return dict(receivers=count, sha256=digest.hexdigest())


def collect():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    report = {}
    for level in range(1, 6):
        old, fine = Screen(level - 1), Screen(level)
        for rule in ("hinge", "flat"):
            row = check_level(old, fine, rule)
            if level <= 2:
                row["probe"] = probe(old, fine, rule)
            report[f"{level}-{rule}"] = row
    return report


if __name__ == "__main__":
    data = collect()
    assert data == json.loads(Path(__file__).with_name("receipts.json").read_text())
    for name, row in data.items():
        print(name, row["sides"], row["erased"], row["later_words"])
