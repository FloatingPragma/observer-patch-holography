"""Extrapolate from ordinary transfers and losses to returns without a price input."""

import argparse
from functools import partial
import json
from pathlib import Path

import numpy as np
from scipy.special import log_ndtr

from .. import work_packets
from ..read import delivery
from .rule import BOOKINGS, PRICES, Reaction, contacts


def comparisons(info, tape):
    s, h, f, _ = contacts(info)
    o = s * (tape["lo"] + tape["hi"]) / 2
    z = s * (tape["lo"] - tape["hi"]) / 2
    use = (s != 0) & (z > 0)
    # Opposite contrasts always refuse, independently of the calibration.
    ranks = -np.log(2) - log_ndtr(-z[use] / np.sqrt(3))
    return np.column_stack((h[use], ranks, o[use], f[use] != 0))


def slope_range(example):
    """Eliminate a shared threshold by pairing every move with every hold."""
    _, r, o, moved = example.T
    yes = moved == 1
    if not yes.any() or yes.all():
        raise ValueError("Both choices required")
    lo, hi = 0.0, np.inf
    for rank, field in zip(r[yes], o[yes], strict=True):
        dr, do = rank - r[~yes], field - o[~yes]
        if np.any((dr == 0) & (do >= 0)):
            raise ValueError("Contradictory choices")
        pos, neg = dr > 0, dr < 0
        lo = max(lo, np.max(do[pos] / dr[pos], initial=-np.inf))
        hi = min(hi, np.min(do[neg] / dr[neg], initial=np.inf))
    if lo >= hi:
        raise ValueError("Incompatible slope bounds")
    return lo, hi


def calibrate(training):
    """Use only level 1 ordinary contacts and losses. No return outcomes."""
    if not np.isfinite(training).all() or set(training[:, 0]) != {-1.0, 0.0}:
        raise ValueError("Expected ordinary moves and losses only")
    groups = [training[training[:, 0] == i] for i in (0, -1)]
    a, b = zip(*(slope_range(group) for group in groups), strict=True)
    lo, hi = max(a), min(b)
    if lo >= hi or not np.isfinite(hi):
        raise ValueError("Missing or incompatible calibration")

    def thresholds(group):
        _, r, o, y = group.T
        return float(np.max((lo * r - o)[y == 0])), float(np.min((hi * r - o)[y == 1]))

    x, y = thresholds(groups[0])
    l, h = thresholds(groups[1])
    return dict(
        inverse_slope=(float(lo), float(hi)),
        ordinary=(x, y),
        loss=(l, h),
        opposite=(2 * x - h, 2 * y - l),
        difference=(x - h, y - l),
    )


def predict(box, rank, field):
    """The three alternatives use precisely the same contrasts and readings."""
    lo, hi = box["inverse_slope"]
    answers = {}
    for key in ("opposite", "ordinary", "loss"):
        a, b = box[key]
        move = lo * rank - field > b + 1e-9
        hold = hi * rank - field < a - 1e-9
        answers[key] = np.where(move, 1, np.where(hold, 0, -1))
    return answers


def compare(training, held):
    box = calibrate(training)
    if not np.all(held[:, 0] == 1):
        raise ValueError("Expected only return offers")
    forecasts = predict(box, held[:, 1], held[:, 2])
    observed = held[:, 3]
    scores = {}
    for key, answer in forecasts.items():
        scores[key] = dict(
            correct=int(np.sum(answer == observed)),
            wrong=int(np.sum((answer != -1) & (answer != observed))),
            abstain=int(np.sum(answer == -1)),
        )
    return dict(
        calibration=box, training=len(training), testing=len(held), scores=scores
    )


def study(root):
    ledger = json.loads((root / "manifest.json").read_bytes())
    for tag, setting in PRICES.items():
        train, test = [], []
        for level, seed in BOOKINGS:
            name = f"L{level}-{seed}-spindle-{tag}"
            # As in the primary read, check custody and execution separately.
            receiver = partial(work_packets.receive, reactions=Reaction(setting))
            info, tape, _ = delivery(
                root / "records" / name, ledger[name], level, seed, receive=receiver
            )
            rows = comparisons(info, tape)
            if level == 1:
                train.append(rows[rows[:, 0] != 1])
            else:
                test.append(rows[rows[:, 0] == 1])
        yield tag, compare(np.vstack(train), np.vstack(test))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    print(json.dumps(dict(study(parser.parse_args().root)), indent=2, allow_nan=False))
