"""Discrimination limits of the recorded detector on a fully checked pair."""

import json

import numpy as np

from ..turnaround import forecast as f
from . import pair as r

EPS = 1e-7


def detector(result):
    return abs(result[0] - 1j * result[3]) ** 2 / 2


def extract(h, t, item):
    row = dict(**item, dwell=[], launch=[], reply=[])
    (seq,) = f.transforms(h, t, [row])
    state = f.field.RESET.copy()
    count = 0
    at = {}
    gates = {}
    for name, gate, *_ in seq:
        if name == "free":
            count += 1
        state = gate @ state
        at[count] = state
        gates.setdefault(count, []).append(gate)
    return at, gates


def focused(arms, responses):
    key = r.FOCUS
    (a, p, _), (b, q, _) = responses
    left, right = a[key], b[key]
    if any(
        item["ambiguous"] or (item["t"], item["j"]) != (23, 541)
        for item in (left, right)
    ):
        raise ValueError("different scope")
    if (
        left["closes"][:21] != right["closes"][:21]
        or left["closes"][22:] != right["closes"][22:]
    ):
        raise ValueError("different rendezvous")
    if left["cancel"] != right["cancel"]:
        raise ValueError("different cancellation")
    first, last = [
        extract(h, t, item) for (h, t, _), item in zip(arms, (left, right), strict=True)
    ]
    y, z = (state[23] for state, _ in (first, last))
    np.testing.assert_allclose(
        [detector(y), detector(z)], [p[key], q[key]], atol=1e-9, rtol=0
    )
    for t in (*range(1, 21), 23):
        np.testing.assert_allclose(first[1][t], last[1][t], atol=1e-10, rtol=0)
    signs = [int(sign[22, 541]) for _, _, sign in arms]
    separation = abs(p[key] - q[key])
    predicted = [p[key], q[key]]
    other = [
        value if sign == 1 else 1 - value
        for value, sign in zip(predicted, signs, strict=True)
    ]

    def entropy(a):
        return -a * np.log2(a) - (1 - a) * np.log2(1 - a)

    distance = float(np.sqrt(max(0, 1 - abs(np.vdot(y, z)) ** 2)))
    return dict(
        signs=signs,
        plus=predicted,
        observed_probabilities=other,
        live_transfers=[len(r.moves(item)) for item in (left, right)],
        closes_since_20=[item["closes"][20:] for item in (left, right)],
        cancellation=left["cancel"],
        total_variation=separation,
        best_success=(1 + separation) / 2,
        information_bits=float(
            entropy(np.mean(predicted)) - np.mean(entropy(np.array(predicted)))
        ),
        ideal_detector_distance=distance,
        ideal_detector_success=(1 + distance) / 2,
    )


def dominance(plus, arms):
    # The least favourable assignment can be found one bit at a time.
    x = np.asarray(plus)
    p, q = x.T
    if not np.all((x > EPS) & (x < 1 - EPS)):
        raise ValueError("numerical allowance reaches support")
    first = (p - EPS) / (q + EPS)
    second = (1 - p - EPS) / (1 - q + EPS)
    forward = first[0] * np.minimum(first[1:], second[1:]).prod()
    first = (q - EPS) / (p + EPS)
    second = (1 - q - EPS) / (1 - p + EPS)
    reverse = second[0] * np.minimum(first[1:], second[1:]).prod()
    return dict(plus=float(forward), minus=float(reverse), release_count=len(arms))


def local_budget(item, difference, contrast):
    # If the link could depend on its own transfers and common initialization
    # alone, only changed pulse angles could affect this particular response.
    cost = 0.0
    for t, e, i, j, slot, back, w, _ in item["events"]:
        a, b, x = (w // m % 3 for m in (27, 9, 3))
        if (a + b) % 2 and a != x and difference[: t - 1, e].any():
            raise ValueError("own gain changed before crossing")
        cost += abs(contrast[t - 1, e]) / np.sqrt(12)
    return float(2 * cost)


def all_signs(arms, responses):
    (a, p, _), (b, q, _) = responses
    if a.keys() != b.keys():
        raise ValueError("unmatched releases")
    certain = []
    other = []
    residual = 0.0
    outcomes = []
    same_response_error = 0.0
    _, t, sign = arms[0]
    _, u, second = arms[1]
    rank = [np.cumsum(x != 0).reshape(x.shape) for x in (sign, second)]
    _, recorded = r.pulse.read()
    gain = []
    for tag, (head, tape, _) in zip(("00", "10"), arms, strict=True):
        _, _, _, u0, _, x0 = r.pulse.arrangements(head, tape["lab"])
        np.testing.assert_array_equal(x0 - u0, recorded[tag]["gain"][: r.WINDOW])
        gain.append(x0 - u0)
    difference = gain[0] - gain[1]
    np.testing.assert_array_equal(
        np.flatnonzero(difference[:31].any(axis=0)), [r.pulse.EDGE]
    )
    changed = []
    all_odds = [[p[r.FOCUS], q[r.FOCUS]]]
    diff = (t["lo"] - t["hi"]) - (u["lo"] - u["hi"])
    for origin, row in sorted(a.items()):
        x = row["t"]
        j = row["j"]
        if (x, j) != (b[origin]["t"], b[origin]["j"]):
            raise ValueError("different detector")
        if x < 21:
            if p[origin] != q[origin]:
                raise ValueError("early change")
            continue
        outcomes.append([int(sign[x - 1, j]), int(second[x - 1, j])])
        if origin != r.FOCUS:
            all_odds.append([p[origin], q[origin]])
        if outcomes[-1][0] != outcomes[-1][1]:
            changed.append([origin, x, j, *[int(m[x - 1, j]) for m in rank]])
        if row["events"] == b[origin]["events"]:
            err = max(abs(diff[k - 1, e]) for k, e, *_ in row["events"])
            same_response_error = max(same_response_error, float(err))
        if abs(p[origin] - q[origin]) <= EPS:
            residual += abs(p[origin] - q[origin])
            continue
        certain.append(
            dict(
                origin=origin,
                label=x,
                detector=j,
                plus=[p[origin], q[origin]],
                signs=outcomes[-1],
                same_contacts=row["events"] == b[origin]["events"],
            )
        )
        if origin != r.FOCUS:
            if row["events"] != b[origin]["events"]:
                raise ValueError("different contact history")
            certain[-1]["local_bound"] = local_budget(row, difference, diff)
            other.append(certain[-1])

    def tv(subset):
        # Each arm specifies a product law for distinct detector draws.
        # Enumerate the compact set of changed factors only.
        if len(subset) > 16:
            raise ValueError("too many terms")
        prob = np.ones((2, 1))
        for row in subset:
            col = np.array(row["plus"])[:, None]
            prob = np.column_stack((prob * col, prob * (1 - col)))
        np.testing.assert_allclose(prob.sum(axis=1), 1, atol=1e-13, rtol=0)
        return float(np.sum(abs(prob[0] - prob[1])) / 2)

    return dict(
        changed_above_tolerance=certain,
        max_contrast_change_same_contacts=same_response_error,
        changed_actual_signs=sum(i != j for i, j in outcomes),
        changed_ranks=changed,
        odds_floor=dominance(all_odds, outcomes),
        variation_selected=tv(certain),
        variation_others=tv(other),
        omitted_bound=residual,
        combined_numerical_allowance=2 * len(outcomes) * EPS,
    )


def report(arms=None):
    if arms is None:
        arms = r.pair()
    responses = [r.readouts(h, t) for h, t, _ in arms]
    return dict(
        manifest=r.MANIFEST,
        reader_difference=[e for *_, e in responses],
        census=r.census(*responses),
        target=focused(arms, responses),
        matched=all_signs(arms, responses),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
