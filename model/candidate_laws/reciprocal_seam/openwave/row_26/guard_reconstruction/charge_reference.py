"""A paired neutral-guard reference with explicit compensating charges on enrolled seams."""

from collections import Counter, deque
from fractions import Fraction as Q
from itertools import product

from ....electric import CHARGE_THIRDS, repair_terms
from ..signed_loop import require
from .work import KAPPA, REFINEMENTS, resident_spectrum, meters


def mean_charge(words, agreement):
    grouped = {True: [], False: []}
    for word, (signs, weight) in words.items():
        fine = [
            sum(CHARGE_THIRDS[x] for x in stocks)
            for stocks in product(*(REFINEMENTS[x] for x in word))
        ]
        require(len(fine) == weight, "Charge census lost a refinement")
        grouped[signs[0] == signs[1]].extend(fine)
    return sum(
        p * Q(sum(grouped[g]), len(grouped[g]))
        for g, p in [(True, agreement), (False, 1 - agreement)]
    )


def compensated_reference(roles, at, schedule, owners, bonds):
    hub, left, guard, next_hub, right, private = roles
    # Six distinct positive compensators, outside every measured source bond.
    occupied = {v for pair in bonds for v in pair}
    parents = {hub: None}
    queue = deque([hub])
    donors = []
    while queue and len(donors) < 6:
        u = queue.popleft()
        if u not in occupied:
            donors.append(u)
        for v in sorted(at(u)):
            if v not in parents:
                parents[v] = u
                queue.append(v)
    require(len(donors) == 6, "Missing compensators")
    increments = {}
    for signs in product(range(2), repeat=2):
        stocks = {u: 4 for u in owners}
        double = []
        for sign, (a, b) in zip(signs, (schedule[2], schedule[4]), strict=True):
            stocks[a], stocks[b] = (6, 0) if sign else (0, 6)
            double.append(a if sign else b)
        flux = Counter()
        for receiver, suppliers in zip(double, (donors[:3], donors[3:]), strict=True):
            paths = {receiver: None}
            q = deque([receiver])
            while q and not all(a in paths for a in suppliers):
                a = q.popleft()
                for b in sorted(at(a)):
                    if b not in paths:
                        paths[b] = a
                        q.append(b)
            for u in suppliers:
                while u != receiver:
                    v = paths[u]
                    flux[tuple(sorted((u, v)))] += 1 if u < v else -1
                    u = v
        div = Counter()
        for (a, b), v in flux.items():
            div[a] += v
            div[b] -= v
        charges = {u: CHARGE_THIRDS[s] for u, s in stocks.items()} | {
            u: 1 for u in donors
        }
        require(
            all(div[u] == charges.get(u, 0) for u in div.keys() | charges.keys()),
            "Incomplete Gauss reference",
        )

        def branch_records(st):
            branches = [(st.copy(), dict(flux), (), Q(1))]
            for a, b in schedule:
                exits = []
                edge = tuple(sorted((a, b)))
                orient = 1 if a < b else -1
                for inverse, field, collars, amp in branches:
                    for t in repair_terms(
                        inverse[a], inverse[b], orient * field.get(edge, 0)
                    ):
                        marks = collars if t.collar is None else (*collars, t.collar)
                        exits.append(
                            (
                                inverse | {a: t.left, b: t.right},
                                field | {edge: orient * t.flux},
                                marks,
                                amp * Q(t.amplitude),
                            )
                        )
                branches = exits
            require(
                len(branches) == 16 and all(len(m) == 2 for _, _, m, _ in branches),
                "Lost birth outcomes or changed a quiet booking",
            )
            return [(f, m, p) for _, f, m, p in branches]

        held = stocks.copy()
        if signs == (0, 0):
            held[guard] = 0
        require(
            all(CHARGE_THIRDS[held[u]] == CHARGE_THIRDS[stocks[u]] for u in owners)
            and branch_records(held) == branch_records(stocks),
            "Charge, collar or field leaked into the paired read",
        )

        def energy(st):
            word = [0 if st[u] == 0 else 2 if st[u] == 6 else 1 for u in owners]
            # Translating the reference of any electric pointer preserves the
            # coherences used by the parity measurement. The parked donors are
            # outside all incident bonds and cancel separately.
            spectra = resident_spectrum(
                word, owners, bonds, schedule, refinements=((0,), (4,), (6,))
            )
            return sum(
                KAPPA * load + odd for load, odd in (meters(s, 1) for s in spectra)
            )

        increments[signs] = energy(held) - energy(stocks)
    switch = increments[0, 0]
    require(
        switch > 0 and all(v == 0 for k, v in increments.items() if k != (0, 0)),
        "Unexpected control response",
    )
    # In both arm families each birth has equal odds for its two orientations.
    # At agreement x the (0,0) preparation has weight x/2.
    change = (Q(25, 44) - Q(6, 11)) * switch / 2
    return dict(
        positive_charge_owners=donors,
        source_charge_thirds=-6,
        sharp_neutral_guard_switch_energy=str(switch),
        paired_agreement_energy_change=str(change),
        normalized_change=str(change / switch),
        identical_signed_fields_and_birth_collars_per_pair=True,
    )
