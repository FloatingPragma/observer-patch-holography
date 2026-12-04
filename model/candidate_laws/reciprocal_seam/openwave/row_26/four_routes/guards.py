"""Compare the ordinary shared guard with a chain and a two-path formation experiment."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import log
from struct import unpack_from

from sympy import Matrix, eye

from ....electric import repair_terms
from ...row_28.clocked_waist_ambiguity import inventory, relay
from ..causal_stationarity.shared_birth_diamond import enrolled_graph
from ..signed_loop import require

MARIO_HEAD = "3c1457670e208f235b76feab1ae6ade6ed8ba0e3"
SHARED = (
    (1597173349, 1597173370),
    (1597173349, 1597173357),
    (1597173349, 1597173351),
    (1597173354, 1597173357),
    (1597173354, 1597173365),
)
BIRTHS = (SHARED[2], SHARED[4])


def load(stock):
    return 0 if stock == 0 else 2 if stock == 6 else 1


def coarse_rule():
    rule = {}
    for a, b in product(range(7), repeat=2):
        values = {(load(t.left), load(t.right)) for t in repair_terms(a, b)}
        require(len(values) == 1, "A sharp primary has multiple coarse exits")
        result = values.pop()
        key = (load(a), load(b))
        require(
            key not in rule or rule[key] == result,
            "Hidden slot changes the coarse detector",
        )
        rule[key] = result
    return rule


def census(schedule, births, rule):
    owners = sorted({a for pair in schedule for a in pair})
    indexes = {a: i for i, a in enumerate(owners)}
    bookings = [(indexes[a], indexes[b]) for a, b in schedule]
    terminal = [schedule.index(b) for b in births]
    weights = Counter()
    accepted = {}
    for word in product(range(3), repeat=len(owners)):
        state = list(word)
        signs = []
        for a, b in bookings:
            before = state[a], state[b]
            state[a], state[b] = rule[before]
            signs.append(before[0] // 2 if before != (state[a], state[b]) else -1)
        signed = tuple(signs[i] for i in terminal)
        weight = 5 ** word.count(1)
        weights[signed] += weight
        if min(signed) >= 0:
            accepted[word] = (signed, weight)
    require(sum(weights.values()) == 7 ** len(owners), "Incomplete portfolio")
    total = sum(weights.values())
    both = sum(v for (a, b), v in weights.items() if min(a, b) >= 0)
    agree = weights[0, 0] + weights[1, 1]
    left = sum(v for (a, _), v in weights.items() if a >= 0)
    right = sum(v for (_, b), v in weights.items() if b >= 0)
    return {
        "owners": owners,
        "schedule": schedule,
        "counts": {f"{a},{b}": v for (a, b), v in sorted(weights.items())},
        "agreement_given_both": str(Q(agree, both)),
        "sign_blind_birth_ratio": str(Q(both * total, left * right)),
        "both_birth_weight": both,
        "total": total,
    }, accepted


def shared_source(row, rule):
    peers = enrolled_graph(row)

    def rank(a, b):
        neighbors, records = row(a)
        return unpack_from("<H", records, 8 + 2 * neighbors.index(b))[0]

    require(
        all(b in peers(a).values() and rank(a, b) == rank(b, a) for a, b in SHARED),
        "Missing native guard",
    )
    # Reconstruct every earlier incident contact of every relevant service.
    pending = list(BIRTHS)
    complete = set()
    while pending:
        e = pending.pop()
        if e in complete:
            continue
        complete.add(e)
        for a in e:
            pending.extend(
                tuple(sorted((a, b)))
                for b in peers(a).values()
                if rank(a, b) < rank(*e)
            )
    require(
        complete == set(SHARED)
        and sorted(SHARED, key=lambda e: rank(*e)) == list(SHARED),
        "Different native Book",
    )
    result, openings = census(list(SHARED), BIRTHS, rule)
    require(
        result["both_birth_weight"] == 132
        and result["agreement_given_both"] == "6/11"
        and len(openings) == 12,
        "Different shared-guard source",
    )
    x = Q(6, 11)
    deriv = 0.0
    for signs, weight in openings.values():
        same = signs[0] == signs[1]
        p = Q(weight, 132)
        deriv -= (p / (x if same else x - 1)) * log(p)
    require(abs(deriv - log(5) / 6) < 1e-14, "Different opening entropy slope")
    owners = result["owners"]
    baselines = {}
    changed_loads = set()
    for word in openings:
        new = dict(zip(owners, word, strict=True))

        def reread(a):
            links, r = row(a)
            if a in new:
                r = r.copy()
                r[0] = new[a]
            return links, r

        for home in owners:
            depths = inventory(home, peers, stop=5)
            readings, *_ = relay(home, depths, reread, peers, lambda a, b: 0, stop=5)
            changed_loads.add(tuple(readings[a][2] for a in owners))
            vector = [list(readings[a][:2]) for a in owners]
            require(
                home not in baselines or baselines[home] == vector,
                "Sign class changes the journal aperture",
            )
            baselines[home] = vector
    require(len(changed_loads) == 12, "Opening words indistinguishable")
    guardindex = owners.index(1597173357)
    with_single = [(s, w) for word, (s, w) in openings.items() if word[guardindex] == 1]
    conditioned = Q(
        sum(w for (a, b), w in with_single if a == b), sum(w for s, w in with_single)
    )
    require(
        conditioned == Q(1, 2), "Retaining common guard no longer screens correlation"
    )
    return result | {
        "entropy_slope_nats": deriv,
        "native_service_ranks": [rank(*e) for e in SHARED],
        "observer0_archived_opening": [int(row(a)[1][0]) for a in owners],
        "visible_words": len(openings),
        "agreement_given_shared_single": str(conditioned),
        "owners_arrival_version_and_ingress": baselines,
    }


def mediated_force(row, ring):
    rule = coarse_rule()
    source = shared_source(row, rule)
    # The unread comparison with a newly prepared site is the native coarse
    # transition. We retain all failed births when measuring the scalar ratio.
    weights = (1, 5, 1)
    k = Matrix(
        3, 3, lambda i, j: sum(weights[b] for b in range(3) if rule[i, b][1] == j)
    )
    stationary = Matrix([[Q(1, 8), Q(6, 8), Q(1, 8)]] * 3)
    require(k * k == eye(3) + 48 * stationary, "Two-step transfer law changed")
    chains = []
    for n in range(5):
        head = n + 1
        schedule = [(i, i + 1) for i in range(head)] + [(0, n + 2), (head, n + 3)]
        res, _ = census(schedule, schedule[-2:], rule)
        chains.append({k: v for k, v in res.items() if k not in ("owners", "schedule")})
    # An actual ring, two independently operated guard routes and private births.
    peers = enrolled_graph(row)
    for start in range(3):
        arc = ring[start:] + ring[:start]
        outer = [sorted(set(peers(a).values()) - set(ring)) for a in (arc[0], arc[3])]
        if all(outer) and outer[0][0] != outer[1][0]:
            break
    else:
        raise ValueError("No two opposite enrolled private heads")
    ways = [
        list(zip(arc[:3], arc[1:4])),
        list(zip([arc[0], arc[5], arc[4]], [arc[5], arc[4], arc[3]])),
    ]
    births = [(arc[0], outer[0][0]), (arc[3], outer[1][0])]
    require(
        all(b in peers(a).values() for a, b in [*ways[0], *ways[1], *births]),
        "Incomplete parallel guard",
    )
    networks = {}
    for name, guards in (
        ("upper", ways[0]),
        ("lower", ways[1]),
        ("both", ways[0] + ways[1]),
        ("reverse_order", ways[1] + ways[0]),
    ):
        networks[name], _ = census(guards + births, births, rule)
    return {
        "pr_head": MARIO_HEAD,
        "shared_source": source,
        "unread_numerator_matrix": k.tolist(),
        "stationary_distribution": ["1/8", "3/4", "1/8"],
        "chains_in_order_of_intermediate_owner_count": chains,
        "two_path_network": networks,
    }
