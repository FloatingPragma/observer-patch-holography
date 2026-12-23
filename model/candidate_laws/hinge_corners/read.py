"""Recover a two-step operator from external words only."""

import json
import random
import numpy as np
from flint import fmpz_mat

from .kernel import contacts, release


def recover(s, books, straight):
    peer, corner, back = [v[:, :, :3] for v in contacts(s, straight)]
    outgoing_sign = np.sign(books[0, peer, corner, back])
    copies = books[1:, peer, corner, back] * outgoing_sign + 5 * books[:-1]
    if np.any(copies % 10) or np.any(copies != copies[:, :, :, :1]):
        raise ValueError("Inconsistent external replies")
    # Change one reported return per home, corner and observation.
    copies[:, :, :, 0] += 10
    mean = np.sort(copies, axis=3)[:, :, :, 1] // 10
    if not np.array_equal(mean, copies[:, :, :, 2] // 10):
        raise AssertionError("Majority error")
    return mean


def training(focus, others):
    """Three components at lag two, then current centre and shuffled panel."""
    panel = [focus, *others]

    def features(t):
        return focus[t - 2] + [x for item in panel for x in item[t]]

    def system(indices):
        return (
            fmpz_mat([features(t) for t in indices]),
            fmpz_mat([focus[t + 2] for t in indices]),
        )

    # Index zero is the first arrival.
    a, b = system(range(2, 50))
    augmented = fmpz_mat([u + v for u, v in zip(a.tolist(), b.tolist(), strict=True)])
    matrix, d, rank = augmented.rref()
    if rank != 24 or a.rank() != 24:
        raise ValueError(f"Training rank {a.rank()} of 24, augmented rank {rank}")
    fit = fmpz_mat([r[-3:] for r in matrix.tolist()[:24]]) / d
    test, expected = system(range(50, 66))
    if test * fit != expected:
        raise AssertionError("Held predictions failed")
    return (
        np.array([[int(v) for v in row] for row in fit.tolist()])
        .T.reshape(3, 8, 3)
        .transpose(1, 0, 2)
    )


def routes(s, first, straight):
    """At the first arrival positive launches reveal the incoming signs."""
    g, j, _ = [v[:, :, :3] for v in contacts(s, straight)]
    signs = np.sign(first)

    def action(triple):
        return (triple[g, j] * signs).sum(axis=-1)

    def other(triple):
        return action(action(triple)) + 3 * triple

    return other


def fit_panel(s, books, z):
    order = [int(g) for k in s.across[0] for g in s.across[k] if g != 0]
    random.Random(14130242).shuffle(order)
    fit = training(z[:, 0].tolist(), [z[:, i].tolist() for i in order])
    # Post-fit audit of all inferred paths, signs and permutations.
    other = routes(s, books[0], False)
    for h, block in zip(order, fit[2:], strict=True):
        for col in range(3):
            pulse = np.zeros((s.n_homes, 3), dtype=int)
            pulse[h, col] = 1
            assert np.array_equal(block[:, col], 4 * other(pulse)[0])
    return fit, order


def forecast(first_four, other, fit, count, remove=False):
    if len(first_four) != 4:
        raise ValueError("Four initial readings required")
    old, now = fit[:2].astype(object)
    strength = int(abs(fit[2:]).max())
    if remove:
        now = int(sum(now[0])) * np.eye(3, dtype=object)
    z = list(first_four)
    for _ in range(count):
        z.append(z[-4] @ old.T + z[-2] @ now.T + strength * other(z[-2]))
    return np.array(z[4:])


def compare(expected, actual):
    err = expected - actual
    return dict(
        triples=int(np.all(err == 0, axis=2).sum()),
        sums=int((err.sum(axis=2) == 0).sum()),
        contrasts=int(np.all(err == err[:, :, :1], axis=2).sum()),
    )


def survey():
    data = {}

    def read(level, seed, steps, root=0, reverse=False, straight=False):
        s, b, digest = release(level, seed, steps, root, reverse, straight)
        z = recover(s, b, straight)
        data["control" if straight else str(level)] = dict(
            seed=seed,
            root=root,
            reverse=reverse,
            straight=straight,
            steps=steps,
            sha256=digest,
            means=z.size,
        )
        return s, b, z

    read(0, 14130241, 24)
    s, b, z = read(2, 14130242, 69)
    fit, order = fit_panel(s, b, z)
    data["2"].update(fit=fit.tolist(), panel=order, held=16, rank=24)
    for straight in (False, True):
        s, b, z = read(3, 14130243, 25, 7, True, straight)
        other = routes(s, b[0], straight)
        receipt = data["control" if straight else "3"]
        for remove in (False, True):
            predicted = forecast(z[:4], other, fit, 20, remove)
            receipt["equal" if remove else "learned"] = compare(predicted, z[4:])
    return data


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
