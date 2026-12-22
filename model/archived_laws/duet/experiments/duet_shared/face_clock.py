"""What observer 13's ordered face answers distinguish with all prices hidden."""

import argparse
import json
from math import log
from pathlib import Path

import numpy as np

from . import echo, echo_clocks, face_read, face_trial as trial, flight, outside


def words(reports):
    """Only the five bits, in local order on the front face."""
    seen = []
    for (kind, homes), serial, bits, *_ in reports:
        if kind == "face":
            assert tuple(homes) == tuple(range(10, 15))
            seen.append((serial, sum(int(b) << i for i, b in enumerate(bits))))
    return tuple(word for _, word in sorted(seen))


def emissions(shared):
    """Probability of each word given the incoming pair."""
    p, z = echo_clocks.P, echo_clocks.Q / echo_clocks.P
    holders = np.array([[h in pair for h in range(10, 15)] for pair in outside.PAIRS])
    ready = np.arange(32)[:, None, None] & (1 << np.arange(5))

    def independent(rates):
        return np.prod(np.where(ready, rates, 1 - rates), axis=2)

    if shared:
        return z * independent(p) + (1 - z) * independent(p * ~holders)
    return independent(np.where(holders, p * z, p))


def instrument(name):
    """Integrate all the questions 13 does not use between two face reports."""
    shared = name == trial.candidate.NAME
    cap = trial.schedule(name)[0]
    pairs = outside.PAIRS
    index = {e: i for i, e in enumerate(pairs)}
    starts = np.zeros((2, len(pairs)))
    neighbours = outside.contacts()
    p, q = echo_clocks.P, echo_clocks.Q
    loss = np.zeros((len(pairs), len(pairs)))
    for i, (a, b) in enumerate(pairs):
        if b in neighbours[a]:
            group = trial.group((a, b))
            starts[:, i] = {
                "caps": (cap / 10, 0),
                "ring": ((1 - cap) / 10, 0),
                "spokes": (0, 1 / 10),
            }[group]
        for h, k in ((a, b), (b, a)):
            for dest in neighbours[h]:
                if dest == k:
                    loss[i, i] += 1 if shared else q / p
                else:
                    loss[i, i] += 1
                    loss[i, index[tuple(sorted((k, dest)))]] -= 1
    # In units of one face offer, the directed transfer rate is 48*p*q/600.
    kernel = np.linalg.inv(np.eye(len(pairs)) + (48 * p * q / 600) * loss)
    finish = 1 - kernel.sum(axis=1)
    assert kernel.min() > 0 and finish.min() > 0
    return starts, kernel, finish, emissions(shared)


def scores(name, pages):
    """Conditional log probabilities given the length of each clock record.

    The two columns follow the supplied order belts, spokes. Process the
    longest records first, dropping completed records from the batch.
    """
    starts, kernel, finish, emission = instrument(name)
    order = sorted(range(len(pages)), key=lambda k: -len(pages[k]))
    lengths = np.array([len(pages[i]) for i in order])
    n = len(order)
    weights = np.tile(starts, (n, 1))
    total = np.zeros((n, 2))
    length = starts.copy()
    log_length = np.zeros(2)
    for j in range(max(lengths) + 1):
        m = int(np.count_nonzero(lengths > j))
        if m < n:
            prob = length @ finish
            assert np.allclose(prob[0], prob[1], atol=0, rtol=1e-10)
            stop = (weights[2 * m :] @ finish).reshape(-1, 2)
            total[m:n] += np.log(stop) - np.log(prob) - log_length
        if not m:
            break
        ids = np.fromiter((pages[k][j] for k in order[:m]), dtype=int)
        weights = (weights[: 2 * m] @ kernel) * emission[ids.repeat(2)]
        norm = weights.sum(axis=1)
        total[:m] += np.log(norm.reshape(-1, 2))
        weights /= norm[:, None]
        length = length @ kernel
        reached = length.sum(axis=1)
        log_length += np.log(reached)
        length /= reached[:, None]
        n = m
    assert np.isfinite(total).all()
    return total[np.argsort(order)]


def score_panel(pages):
    """Inputs alternate between arms in each pair. The reader gets no labels."""
    native, shared = (scores(law, pages) for law in ("duet", "duet_shared"))
    difference = shared - native
    law_score = float(difference[::2, 0].sum() + difference[1::2, 1].sum())
    result = {}
    for name, score in (("duet", native), ("duet_shared", shared)):
        odds = score[:, 0] - score[:, 1]
        contrast = odds[::2] - odds[1::2]
        ties = np.abs(contrast) < 1e-10
        result[name] = dict(
            pairs=len(contrast),
            wins=int(np.count_nonzero((contrast > 0) & ~ties)),
            ties=int(ties.sum()),
            log_pair_e=float((log(2) - np.logaddexp(0, -contrast)).sum()),
            log_shared_over_duet=law_score,
        )
    return result


def compare(folder):
    cases = face_read.runs(folder)
    output = {}
    for name in flight.LAWS:
        arms = [
            [
                words(face_read.deliver(echo.packet(folder, r), trial.FRONT))
                for r in cases
                if r["law"] == name and r["arm"] == arm
            ]
            for arm in trial.ARMS
        ]
        pairs = [page for duo in zip(*arms, strict=True) for page in duo]
        output[name] = score_panel(pairs)[name]
    return output


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    print(json.dumps(compare(parser.parse_args().folder)))
