"""One vacancy among nine ordered stocks. Distances count enrolled links."""

from math import cos, sin, sqrt, pi
import numpy as np
from ...row_13.uniform_release.measure import require

ANGLES = [pi * k / 18 for k in (1, 2, 3)]
EXPOSURE = 2**-12
# Slot of each ranked stock as a function of the vacancy position.
SLOTS = np.array([[i + (i >= h) for i in range(9)] for h in range(10)])
CENTRE = SLOTS.mean(axis=1)


def shell(kinetic):
    x, y, z = kinetic
    a = (4 / y - 1 / x) / (y - x)
    b = 1 / x - a * x
    require(min(a, b) > 0, "Positive shell through first two kicks")
    held = 18 / (b + sqrt(b * b + 36 * a))
    return {
        "inferred_rest": b / (2 * a),
        "third_predicted": held,
        "third_actual": z,
        "relative_miss": held / z - 1,
    }


def cuts(q, prob, link):
    # Retain the signed current between vacancy h and h+1. Compute charges
    # around each possible centre before averaging the two endpoints.
    radius = abs(9 * SLOTS - 9 * CENTRE[:, None])
    require(np.max(abs(radius - np.rint(radius))) < 1e-10, "Integer distances in ninths")
    masks = np.rint(radius)[:, :, None] <= 9 * np.arange(6)
    charges = np.einsum("xi,hir->xhr", q, masks) / 3
    operator = (charges[:, :-1] + charges[:, 1:]) / 2
    ordinary = np.einsum("xh,xhr->r", prob, charges)
    moved = np.einsum("xh,xhr->r", link, operator) / link.sum()
    require(
        abs(ordinary[-1] - moved[-1]) < 1e-12 and abs(moved[-1] - q[0].sum() / 3) < 1e-12,
        "Whole group charge",
    )
    return {"initial": ordinary.tolist(), "current_weighted": moved.tolist()}


def score(q, prob, K):
    # Trace the two observed pointer quadratures against a full exchange
    # transposing the unique eligible ranks along the same open chain.
    diff = q[:, None, :] != q[None, :, :]
    a, b = np.where(diff.sum(2) == 2)
    require(len(a) == 648, "Eligible assignment exchanges")
    half_sum = 0.0
    for i, j in zip(a, b, strict=True):
        u, v = np.flatnonzero(diff[i, j])
        change = q[i, u] - q[i, v]
        require(q[i, u] == q[j, v] and q[i, v] == q[j, u], "Permuted indicators")
        for h in range(10):
            p, r = SLOTS[h, [u, v]]
            norm = change**2 * K[p:r, p:r].sum()
            half_sum += sqrt(prob[i, h] * prob[j, h]) * np.exp(-norm / 72)
    return half_sum


def readings(q, amplitudes, F):
    prob = amplitudes**2 / (amplitudes**2).sum()
    edges = np.sqrt(prob[:, :-1] * prob[:, 1:]) * F
    A = edges.sum()
    v = [A * sin(theta) / 9 for theta in ANGLES]
    cost = [A * (1 - cos(theta)) for theta in ANGLES]
    # Independent contact against the second position port at a quarter turn.
    # Start with vacancy h. A transfer h -> h+1 would displace the stock left.
    # Positive kick favours the other direction. Record the vacancy h probability.
    left = prob[:, :-1].sum(axis=0)
    right = prob[:, 1:].sum(axis=0)
    source = (left + right) / 2
    impulse = sin(ANGLES[-1]) * edges.sum(axis=0)
    plus, minus = source + impulse, source - impulse
    require(
        min(plus.min(), minus.min()) >= 0 and abs((plus - minus).sum() / 18 - v[-1]) < 1e-12,
        "Quarter turn",
    )
    return {
        "overlap_sum": A,
        "speed_slope": A / 81,
        "inverse_slope": 81 / A,
        "initial_speed": v,
        "kinetic_gain": cost,
        "common_shell": shell(cost),
        "vacancy_left_positive_kick": plus.tolist(),
        "vacancy_left_negative_kick": minus.tolist(),
        "profile": cuts(q, prob, edges),
        "vacancy_probabilities": prob.sum(axis=0).tolist(),
    }


def analyse(q, moves, P, K, pulse, sign):
    k = P @ K @ P.T
    direct = np.diag(k)
    vacuum = np.exp(-np.einsum("xhi,ij,xhj->xh", moves, K, moves) / 72)
    require(vacuum.max() < 1 + 1e-11 and vacuum.min() > 0, "Vacuum herald")
    F = np.exp(-(q**2) * direct / 72)
    controlled = np.exp(-(q**2) * pulse / 72)
    uniform = np.ones_like(vacuum)
    natural = readings(q, vacuum, F)
    balanced = readings(q, uniform, F)
    inherited = readings(q, uniform, np.ones_like(F))
    for summary, amp in ((natural, vacuum), (balanced, uniform)):
        summary["group_score"] = score(q, amp**2 / (amp**2).sum(), k)
    balanced["pulse_predicted_overlap_sum"] = controlled.sum() / 810
    require(abs(controlled.sum() / 810 - balanced["overlap_sum"]) < 2e-10, "Pulse prediction")
    # A real control with the two weak labels exchanging roles: the double
    # keeps its total charge, and the two classes are interchanged.
    reversed_q = np.where(q == 1, 1, -3 - q)
    flipped = readings(reversed_q, uniform, np.exp(-(reversed_q**2) * direct / 72))
    # Equal superposition of the two contiguous nine-site alternatives.
    # The minimal word crosses each interior bond exactly once, in order.
    translate = np.exp(-np.einsum("xi,ij,xj->x", q, k, q) / 72)
    require(np.max(abs(moves[:, 0] - moves[:, -1] + q @ P)) < 1e-10, "One full translation")
    return {
        "charge": sign,
        "vacuum_acceptance": np.mean(vacuum**2),
        "uniform_filter_ceiling": np.min(vacuum) ** 2,
        "actual_herald": natural,
        "uniform_vacuum": balanced,
        "untreated": inherited,
        "reversed_weak_overlap": flipped["overlap_sum"],
        "compact_transfer_factor": translate.mean(),
    }


def compare(pair):
    out = {}
    for key in ("actual_herald", "uniform_vacuum", "untreated"):
        a, b = (arm[key] for arm in pair)
        rate = b["overlap_sum"] / a["overlap_sum"]
        excess = np.array(b["initial_speed"]) - a["initial_speed"]
        # H lies between 8 I and 25 I. Bound the odd response at positive
        # finite time by the third derivative of the displacement.
        error = 2 * 17**2 / 9 * EXPOSURE**2 / 6
        out[key] = {
            "neutral_over_positive_inverse_slope": rate,
            "duration": EXPOSURE,
            "positive_minus_neutral_speed": excess.tolist(),
            "joint_finite_speed_gap_error_upper": error,
            "positive_minus_neutral_displacement_bounds": [
                [float((v - error) * EXPOSURE), float((v + error) * EXPOSURE)] for v in excess
            ],
        }
    for i in (0, 1):
        require(
            abs(pair[i]["reversed_weak_overlap"] - pair[1 - i]["uniform_vacuum"]["overlap_sum"])
            < 1e-13,
            "Changed weak charge law exchanges responses",
        )
    return out
