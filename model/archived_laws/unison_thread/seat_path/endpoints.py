"""Predict every isolated Thread launch through the next close or first uncertainty."""

from dataclasses import dataclass
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr, roots_legendre

from ...chime import sphere
from ...unison.candidate import appointments
from ..first_move.settings import isolated
from ..seat_wave import launch_check, stay

HERE = Path(__file__).parent
CASES = ("1962001", "1962002", "1962003", "1963001", "1973001")
SHAS = {
    launch_check.PACKET: "09c13f75a9454b3339f8d2017a93bbf16df7504c3c7a59de4a36eea9a99708d5",
    stay.PACKET: "ff12d48fa43daa61bf514c17788feacb8db086cfb5496fa41dcb96bc04812b8f",
}
ORDERS = tuple(permutations(range(3)))
CENSORED = -1


@dataclass
class Survey:
    head: dict
    words: np.ndarray
    slots: np.ndarray
    rows: np.ndarray
    signed: np.ndarray
    cutoff: int


def archives():
    """Check portable projections from the fully verified settlements."""
    for path, digest in SHAS.items():
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError("different field or motion archive")
    limits = {}
    for name in ("launch", "larger", "repeat_launch"):
        limits.update(json.loads((stay.PACKET.parent / (name + ".json")).read_bytes()))
    with (
        np.load(launch_check.PACKET, allow_pickle=False) as first,
        np.load(stay.PACKET, allow_pickle=False) as all_rows,
    ):
        for key in CASES:
            source = all_rows if key == "1973001" else first
            head = json.loads(source[key + "_through"].item())
            slots = source[key + "_orders"]
            words = (
                sphere._codes(head)
                .reshape(len(head["faces"]), -1, 3)
                .transpose(1, 0, 2)
            )
            n = limits[key]["labels"]
            if len(words) <= n or slots.shape != words.shape or "seed" in head:
                raise ValueError("incomplete or unredacted prefix")
            yield (
                key,
                Survey(
                    head,
                    words,
                    slots,
                    all_rows[key + "_rows"],
                    all_rows[key + "_signed"],
                    n,
                ),
            )


def weights(m, threshold=0.5):
    """Integrate over the middle of three independent Gaussian meters."""
    x, w = roots_legendre(96)
    z = (threshold - m) / np.sqrt(3)
    result = []
    for i, j, k in ORDERS:
        cut = np.clip(z[:, j, None], -10.0, 10.0)

        def integrate(start, end, below):
            u = start + (end - start) * (1 + x) / 2
            common = w * ((end - start) / 2) * np.exp(-u * u / 2) / np.sqrt(2 * np.pi)
            upper = ndtr((m[:, i, None] - m[:, j, None]) / np.sqrt(3) - u)
            lower = ndtr((m[:, j, None] - m[:, k, None]) / np.sqrt(3) + u)
            if below:
                outside = ndtr(-z[:, i, None])
                return (
                    (common * lower * (upper - outside)).sum(1),
                    (common * lower * outside).sum(1),
                )
            outside = ndtr(z[:, k, None])
            return (
                (common * upper * outside).sum(1),
                (common * upper * (lower - outside)).sum(1),
            )

        result.extend(integrate(-10.0, cut, True))
        result.extend(integrate(cut, 10.0, False))
    answer = np.column_stack(result)
    if not np.all(answer > 0) or not np.allclose(answer.sum(1), 1, atol=1e-12, rtol=0):
        raise ValueError("invalid rank weights")
    return answer


def models(signed):
    full, separate = signed
    joint = weights(full)
    return dict(
        joint=joint,
        additive=weights(separate),
        symmetric=(joint + weights(-full)) / 2,
        zero=weights(full, 0.0),
    )


def cones(loads, neighbors, ballot):
    """Certify the route using the prior loads and the fixed tied order."""
    active = set(np.flatnonzero(loads != 1).tolist())
    sets = [set() for _ in loads]
    for a in active:
        for j in neighbors[a]:
            sets[j].add(a)
    paths = {a: [] for a in active}
    for a, b in ballot:
        if a in active or b in active:
            continue
        left, right = sets[a], sets[b]
        sources = left | right
        for start in {next(iter(x)) for x in (left, right) if len(x) == 1}:
            paths[start].append((a, b, len(sources) > 1))
        sets[a] = sets[b] = sources
    return {
        a: paths[a]
        for a in sorted(active)
        if not sets[a] and all(sets[j] == {a} for j in neighbors[a])
    }


def gates(a, peers, neutral):
    """24 conditional laws starting at a. Last column is censoring."""
    support = sorted({a, *peers, *[j for x, y, _ in neutral for j in (x, y)]}) + [
        CENSORED
    ]
    columns = {v: k for k, v in enumerate(support)}
    origin = columns[a]
    P = np.zeros((24, len(support)))
    P[:, origin] = 1.0
    # An incident edge above threshold is served before the neutral block.
    for before in (True, False):
        for p, order in enumerate(ORDERS):
            for k in range(4):
                row = P[4 * p + k]
                for idx in order[:k] if before else order[k:]:
                    other = columns[peers[idx]]
                    row[origin] = row[other] = (row[origin] + row[other]) / 2
        if before:
            for x, y, blocked in neutral:
                i, j = columns[x], columns[y]
                amount = P[:, i] + P[:, j]
                if blocked:
                    P[:, -1] += amount
                    P[:, i] = P[:, j] = 0
                else:
                    P[:, i] = P[:, j] = amount / 2
    if not np.array_equal(P.sum(1), np.ones(24)):
        raise ValueError("probability balance")
    return support, P


def trace(words, slots, a, q, neutral):
    """Read the two endpoint words only through the next local comparison."""
    edges = {(x, y): blocked for x, y, blocked in neutral}
    path = [int(a)]
    home = a
    slot = 0
    while slot < 3:
        other = int(slots[home, slot])
        if home != a and other != a:
            edge = min(home, other), max(home, other)
            if edges[edge]:
                return path + [CENSORED]
        (partner_slot,) = np.flatnonzero(slots[other] == home)
        pre, peer, post, remote = (
            int(words[home, slot]) // d % 3 for d in (27, 9, 3, 1)
        )
        if pre != 1 + q or peer != 1 or sorted((pre, peer)) != sorted((post, remote)):
            raise ValueError("uncertified movement")
        if int(words[other, partner_slot]) != 27 * peer + 9 * pre + 3 * remote + post:
            raise ValueError("endpoints disagree")
        if pre == post:
            slot += 1
        else:
            path.append(other)
            home = other
            slot = int(partner_slot) + 1
    if int(words[home, 2]) // 3 % 3 != 1 + q:
        raise ValueError("absent at close")
    return path


def trials(survey):
    neighbors = survey.head["neighbors"]
    ballot = appointments(survey.head)[1]
    i = 0
    for k in range(survey.cutoff):
        loads = survey.words[k, :, -1].astype(int) // 3 % 3
        plans = cones(loads, neighbors, ballot)
        if list(plans) != isolated(loads, neighbors, ballot):
            raise ValueError("changed eligibility")
        for a, neutral in plans.items():
            q = int(loads[a]) - 1
            if (k, a, q) != tuple(survey.rows[i]):
                raise ValueError("misaligned prediction")
            yield i, k, a, q, neighbors[a], neutral
            i += 1
    if i != len(survey.rows):
        raise ValueError("lost trials")


def read(survey):
    distributions = models(survey.signed)
    comparisons = {key: [] for key in distributions if key != "joint"}
    rows = []
    expected = np.zeros(3)
    for i, k, a, q, peers, neutral in trials(survey):
        support, P = gates(a, peers, neutral)
        possible = (P > 0).any(0)
        probabilities = {name: rank[i] @ P for name, rank in distributions.items()}
        path = trace(survey.words[k + 1], survey.slots[k + 1], a, q, neutral)
        y = support.index(path[-1])
        p = probabilities.pop("joint")
        if not possible[y]:
            raise ValueError("observed trajectory outside support")
        expected += np.array(
            [p[-1], p[support.index(a)], sum(p[support.index(b)] for b in peers)]
        )
        for key, r in probabilities.items():
            ll = float(np.log(p[y] / r[y]))
            kl = float(p[possible] @ np.log(p[possible] / r[possible]))
            # Descriptive split after the original comparison. Account for
            # the chance of censoring before scoring a certified location.
            if path[-1] == CENSORED:
                status = ll
            else:
                status = np.log1p(-p[-1]) - np.log1p(-r[-1])
            comparisons[key].append((ll, kl, status))
        rows.append((k + 1, a, q, path))
    census = summarize(rows, survey.head["neighbors"])
    scores = {}
    for key, differences in comparisons.items():
        obs, kl, status = np.asarray(differences).sum(0)
        scores[key] = dict(
            log_ratio=float(obs),
            expected=float(kl),
            status=float(status),
            given_certification=float(obs - status),
            verdict="joint"
            if obs > np.log(3000)
            else "control"
            if obs < -np.log(3000)
            else "unresolved",
        )
    return dict(
        census=census,
        expected=dict(
            zip(("censored", "origin", "neighbor"), map(float, expected), strict=True)
        ),
        scores=scores,
    ), rows


def summarize(rows, neighbors):
    complete = [(a, path) for _, a, _, path in rows if path[-1] != CENSORED]
    return dict(
        trials=len(rows),
        censored=len(rows) - len(complete),
        misses=sum(len(path) == 1 for _, path in complete),
        returns=sum(path[-1] == a and len(path) > 1 for a, path in complete),
        neighbor=sum(path[-1] in neighbors[a] for a, path in complete),
        beyond=sum(
            path[-1] != a and path[-1] not in neighbors[a] for a, path in complete
        ),
        multihop=sum(len(path) > 2 for _, path in complete),
        longest=max((len(path) - 1 for _, path in complete), default=0),
    )


def report():
    return {key: read(survey)[0] for key, survey in archives()}


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
