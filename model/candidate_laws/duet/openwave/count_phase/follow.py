"""Subsequent tests. Keep all signed labels out of the endpoint decision."""

from math import exp, log, sqrt

import numpy as np
from scipy.stats import binom

from . import infer, records


def neighbors():
    # Detector 1 sees these three incident pairs and three faces.
    # Record the index of its bit in the ordered participant list.
    return ({0: 0, 1: 1, 5: 0}, {0: 1, 1: 0, 5: 1})


def next_bit(after, price=8):
    edges, faces = neighbors()
    for row in after:
        kind, i, _, mask = row[:4]
        members = faces if kind == 1 else edges
        if i in members:
            j = members[i]
            if row[5][j] != price:
                raise ValueError("Receiver price changed before its next answer")
            return (mask >> j) & 1
    raise ValueError("No receiver question")


def separation():
    """Analytic response of the first later bit. No use in the spectral fit."""
    a = (exp(-4 / 16) + exp(((3 + sqrt(5)) / 2 - 4) / 16)) / 2
    b = exp(-3 / 16)
    return a, b


def decision(test, rates, axis, spec):
    # Change only the hypothesis. Do not rank trials by their positions.
    values = []
    for sign in (1, -1):
        possible = test.copy()
        possible[:, 0] = sign
        values.append(0.99 * infer.probabilities(possible, rates, axis, spec) + 0.005)
    a, b = values
    tag = test[:, 3]
    prefer = (a - b) * (2 * tag - 1)
    actual = test[:, 0]
    hits = [int(np.sum((prefer * sign > 0) & (actual == sign))) for sign in (1, -1)]
    return dict(
        correct=hits,
        tied=int(np.sum(prefer == 0)),
        expected_tag=np.where(actual == 1, a, b),
    )


def secondary(data, result):
    use = np.arange(len(data)) // 2 % 4 == 3
    rates = np.array(result["train"]["rates"])
    fits = result["train"]["fits"]
    models = dict(
        ready=fits["ready"], question=fits["question"], zero=fits["ready"]["zero"]
    )
    report = {}
    for key, spec in models.items():
        rec = decision(
            data[use], rates, "question" if key == "question" else "ready", spec
        )
        prob = rec.pop("expected_tag")
        if key == "ready":
            after = np.array(
                [next_bit(t[2]) for t in records.archived(records.GUIDED)]
            )[use]
            a, b = separation()
            p = b + (a - b) * prob
            base = b + (a - b) * data[~use, 3].mean()
            rec["later"] = dict(
                observed=int(after.sum()),
                expected=float(p.sum()),
                gain=float(
                    np.sum(
                        np.where(after, np.log(p / base), np.log((1 - p) / (1 - base)))
                    )
                ),
            )
        report[key] = rec
    return report


def threshold(p, q, n):
    # With p the smaller success probability, call D from k successes up.
    k = int(np.ceil(n * log((1 - p) / (1 - q)) / log(q * (1 - p) / (p * (1 - q)))))
    return dict(
        n=n,
        k=k,
        low=p,
        high=q,
        error=max(float(binom.sf(k - 1, n, p)), float(binom.cdf(k - 1, n, q))),
    )


def limits():
    gamma = (3 + sqrt(5)) / 2
    # Incoming donor at 7 halves, listener ready. Count actual payments.
    paid = threshold(exp((1 - 3.5) / 16), exp((gamma - 3.5) / 16), 1024)
    # Price-free variant. The listener counts its own net receipts.
    # With at least three, its partner can have at most two spares.
    local = threshold(exp((1 - 3) / 16), exp((gamma - 4) / 16), 8192)
    return dict(paid=paid, local=local)


def receiver(tape, home, priced):
    """Tape entries are (kind, actors, side, local_ready, outcome, donor_halves).

    Start at the first contact of 2 or 5. Neither appears in the guided
    experiment before release. Supply the whole personal list in order.
    """
    if home not in (2, 5):
        raise ValueError("The opening with zero receipts is required")
    target = limits()["paid" if priced else "local"]
    net = hits = seen = 0
    for kind, actors, side, ready, outcome, price in tape:
        if home not in actors:
            raise ValueError("Reader received a different home's question")
        if kind != "reserve":
            continue
        donor = actors[side]
        if ready and donor == 1 and (price == 7 if priced else net >= 3):
            if outcome not in ("waiting", "empty_reserve", "transferred"):
                raise ValueError("Invalid reserve outcome")
            if priced and outcome == "empty_reserve":
                raise ValueError("A funded offer cannot be empty on approval")
            hits += int(outcome != "waiting")
            seen += 1
            if seen == target["n"]:
                return int(hits >= target["k"])
        if outcome == "transferred":
            net += -1 if donor == home else 1
            if not 0 <= net <= 5:
                raise ValueError("Impossible local balance")
    return None


def unguided():
    """Same endpoint and detector, free travel, including all final prices."""
    groups = {h: np.zeros((2, 2), dtype=int) for h in range(7, 11)}
    for _, rows, after in records.archived(records.RELEASE):
        last = rows[-1]
        if (
            last[:2] != [0, 1]
            or last[3:5] != [3, 4]
            or len(last) != 11
            or last[-1] not in range(4)
        ):
            raise ValueError("Unexpected free stop")
        price = last[6][1]
        groups[price][int(last[-1] in (0, 3))] += (next_bit(after, price), 1)
    a, b = separation()
    total = np.ones(1)
    yes = 0
    expected = 0
    out = {}
    for price, cells in groups.items():
        dist = np.ones(1)
        p = np.array([b, a]) * exp((8 - price) / 32)
        for n, r in zip(cells[:, 1], p, strict=True):
            dist = np.convolve(dist, binom.pmf(np.arange(n + 1), n, r))
        y = int(cells[:, 0].sum())
        mu = float(cells[:, 1] @ p)
        out[str(price)] = dict(
            cells=cells.tolist(),
            observed=y,
            expected=mu,
            lower_tail=float(dist[: y + 1].sum()),
            upper_tail=float(dist[y:].sum()),
        )
        total = np.convolve(total, dist)
        yes += y
        expected += mu
    out["all"] = dict(
        observed=yes,
        expected=expected,
        lower_tail=float(total[: yes + 1].sum()),
        upper_tail=float(total[yes:].sum()),
    )
    return out


def diagnostic():
    trials = records.archived(records.GUIDED)
    bits = np.array([next_bit(t[2]) for t in trials])
    tags = np.array([records.count(t)[3] for t in trials])
    a, b = separation()
    result = {}
    for name, use in (
        ("held", np.arange(len(bits)) // 2 % 4 == 3),
        ("all", np.ones(len(bits), bool)),
    ):
        yes = int(bits[use].sum())
        n = int(tags[use].sum())
        m = int(use.sum()) - n
        # Conditional on the actual tags and incoming price, the endpoint
        # read is a sum of two independent binomials.
        chance = binom.pmf(np.arange(n + 1), n, a) @ binom.cdf(
            yes - np.arange(n + 1), m, b
        )
        result[name] = dict(
            observed=yes,
            expected=n * a + m * b,
            lower_tail=float(chance),
            cells=[
                [int(bits[use & (tags == j)].sum()), int(np.sum(use & (tags == j)))]
                for j in (0, 1)
            ],
        )
    return result
