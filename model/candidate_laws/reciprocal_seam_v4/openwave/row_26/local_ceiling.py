"""Aligned shared counts on the two stationary end triples, with and without spin."""

import json
from fractions import Fraction as Q
from math import comb, log
from pathlib import Path

import numpy as np

from . import nested_screen as n

OUT = Path(__file__).with_suffix(".json")
GAIN = (3 * log(3) / 10) / (log(4 / 3) / 5)


def effects(region, site=None):
    """Six times the joint (k, 2j, X) effect, in the determinant Gram basis."""
    w, words, _, _ = n.basis()
    inside = [n.LABELS.index(i) for i in region]
    mask = words[:, inside] != 2
    count = (words[:, inside] == 0).sum(axis=1)
    outside = np.delete(words, inside, axis=1)
    assert np.array_equal(count, 3 - (outside == 0).sum(axis=1))

    # The symmetric projection averages all names among occupied doublet sites.
    # Detector outputs do not include the exterior word or position pattern.
    keys, ids, size = np.unique(
        np.column_stack((outside, mask, count)),
        axis=0,
        return_inverse=True,
        return_counts=True,
    )
    if site is not None:
        # A lossy receiver only reports the event "my name was 0".
        assert site not in region
        yes = words[:, n.LABELS.index(site)] == 0
        assert np.array_equal(
            yes,
            (keys[:, [s for s in n.LABELS if s not in region].index(site)] == 0)[
                ids.ravel()
            ],
        )
        w = w * yes[:, None]
    rows = np.zeros((len(keys), w.shape[1]), dtype=int)
    np.add.at(rows, ids.ravel(), w)
    out = {}
    for k in range(4):
        for x in range(k + 1):
            sel = (keys[:, 6:9].sum(axis=1) == k) & (keys[:, 9] == x)
            assert np.all(size[sel] == comb(k, x))
            full = w[(count == x) & (mask.sum(axis=1) == k)]
            high = (6 // comb(k, x)) * (rows[sel].T @ rows[sel])
            low = 6 * (full.T @ full) - high
            out[k, k, x] = high
            if 0 < x < k:
                out[k, k - 2, x] = low
            else:
                assert not np.any(low)
    return out


def probabilities(region, site=None):
    """Reference, centred cosine and sine derivatives, all rational."""
    w = n.basis()[0]
    g = w.T @ w
    inv = np.rint(360 * np.linalg.inv(g)).astype(int)
    assert np.array_equal(g @ inv, 360 * n.EYE)
    (blank, _), _, den = n.preparation()
    real, imag = n.sweep()
    assert imag.trace() == 0
    out = {}
    # In the nonorthogonal basis an effect acts as G^-1 W.T E W.
    for key, effect in effects(region, site).items():
        op = inv @ effect
        base = Q(int(np.sum(blank * op.T)), 6 * 360 * 42 * den)
        co = Q(int(np.sum(real * op.T)), 16) - Q(73, 672) * int(op.trace())
        si = Q(int(np.sum(imag * op.T)), 16)
        out[key] = base, co / (6 * 360 * 42), si / (6 * 360 * 42)
    return out


def conditional_loss(dist):
    """H(X | k,2j,outer bit). Include both answers without selection."""
    totals = {}
    for (k, j, _, y), p in dist.items():
        totals[k, j, y] = totals.get((k, j, y), 0) + p
    return sum(p * log(totals[k, j, y] / p) for (k, j, _, y), p in dist.items() if p)


def binary_trials(region, probs):
    site = {"GHI": "D", "BFA": "C"}[region]
    yes = probabilities(region, site)
    out = []
    for sign in (-1, 0, 1):
        dist = {}
        for key, p in probs.items():
            one = yes[key][0] + sign * yes[key][1] / 16
            dist[(*key, True)] = one
            dist[(*key, False)] = p[0] + sign * p[1] / 16 - one
        out.append(dist)
    return out


def report(region):
    probs = probabilities(region)
    rows = {}
    for i, name in enumerate(("blank", "cosine", "sine")):
        spin = sum(p[i] * log(j2 + 1) for (_, j2, _), p in probs.items())
        count = sum(p[i] * log(2**k / comb(k, x)) for (k, _, x), p in probs.items())
        row = {"shared": round(spin, 12), "count_only": round(count, 12)}
        if i:
            row["calibrated_count_minus_shared"] = round(GAIN * count - spin, 12)
        rows[name] = row
    lo, mid, hi = map(conditional_loss, binary_trials(region, probs))
    rows["outer_bit_blank_slack_at_least"] = round(mid - (lo + hi) / 2, 15)
    rows["per_x_base_cos_sin"] = {
        f"k={k},2j={j2}": list(map(str, p))
        for (k, j2, x), p in probs.items()
        if 2 * x == k - j2
    }
    return rows


def receipt():
    registration = json.loads(n.OUT.read_text())
    return {
        "scope": "Simulated terminal diagnostics on the stationary singlets. No proper area input.",
        **{
            k: registration[k] for k in ("release", "manifest_sha256", "run", "holders")
        },
        "gain_for_count_only_deviations": round(GAIN, 12),
        "regions": {r: report(r) for r in n.REGIONS},
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
