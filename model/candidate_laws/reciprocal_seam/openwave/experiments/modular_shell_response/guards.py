"""Two recorded guard loads after conditioning only on both booked births forming."""

from collections import Counter, deque
from fractions import Fraction as Q
from itertools import product

from sympy import Matrix, ones

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...row_26.four_routes.guards import census, coarse_rule, load
from ...row_26.guard_reconstruction import sphere_transfer as st
from ...row_26.guard_reconstruction.work import (
    KAPPA,
    OUTCOMES,
    REFINEMENTS,
    resident_spectrum,
)
from ..gravity_records.birth_records import endpoint


def indicator(items):
    return Matrix(
        [[int(value == category) for value in items] for category in sorted(set(items))]
    )


def electric_trace(fine, slots, route):
    """Keep every Born branch and every local charge and electric increment, at all five services."""
    branches = [(fine, (), Q(1))]
    for n, (i, j) in enumerate([*slots, route, route]):
        after = []
        for stocks, history, p in branches:
            passed = (stocks[i], stocks[j])
            terms = repair_terms(*passed) if n < len(slots) else (swap_term(*passed),)
            for term in terms:
                new = list(stocks)
                new[i], new[j] = term.left, term.right
                # The incoming electric field can be any common Gauss-satisfying preparation at
                # fixed sharp charges. The comparison's increment is independent of its offset.
                mark = (tuple(CHARGE_THIRDS[v] for v in new), term.flux, term.collar)
                after.append(
                    (tuple(new), history + (mark,), p * Q(term.amplitude) ** 2)
                )
        branches = after
    result = Counter()
    for terminal, history, p in branches:
        assert not (0 in terminal and 6 in terminal)
        result[history] += p
    assert sum(result.values()) == 1
    return tuple(sorted(result.items()))


def compensation_tree(at, owners, bonds):
    # Every background site carries a single. Choose positive compensators outside
    # the measured bonds; tie the preparation of the electric field to sharp charge only.
    occupied = {u for e in bonds for u in e}
    root = owners[0]
    parent = {root: None}
    queue = deque([root])
    donors = []
    while queue and (len(donors) < 12 or not set(owners) <= parent.keys()):
        i = queue.popleft()
        if i not in occupied and len(donors) < 12:
            donors.append(i)
        for j in sorted(at(i)):
            if j not in parent:
                queue.append(j)
                parent[j] = i
    assert len(donors) == 12 and set(owners) <= parent.keys()
    return parent, donors


def compensate(charges, owners, parent, donors):
    demand = Counter(dict(zip(owners, charges, strict=True)))
    n = -sum(charges)
    assert 0 <= n <= len(donors)
    demand.update(donors[:n])
    residue = demand.copy()
    balance = Counter()
    norm = 0
    for i in reversed(parent):
        j = parent[i]
        if j is not None:
            v = residue[i]
            norm += v * v
            balance[i] += v
            balance[j] -= v
            residue[j] += v
    assert balance == demand
    return norm


def read(archive):
    schedule = st.booking(st.TARGET)
    incident = None
    for radius in (3000, 7904):
        at = st.services(st.mounted_rows(archive, radius))
        assert st.is_source(st.TARGET, at)
        edges = {tuple(sorted((x, y))) for x in st.TARGET for y in at(x)}
        assert incident is None or incident == edges
        incident = edges
    bonds = schedule + sorted(incident - {tuple(sorted(e)) for e in schedule})
    assert len(bonds) == 12
    book, opens = census(schedule, [schedule[2], schedule[4]], coarse_rule())
    owners = book["owners"]
    guard = owners.index(st.TARGET[2])
    private = owners.index(st.TARGET[-1])
    slots = [(owners.index(x), owners.index(y)) for x, y in schedule]
    fine = []
    tags = []
    logs = []
    material = []
    guard_loads = []
    for w, (pair, n) in opens.items():
        refinements = list(product(*(REFINEMENTS[a] for a in w)))
        assert len(refinements) == n
        for word in refinements:
            fine.append(word)
            tags.append((pair, tuple(CHARGE_THIRDS[a] for a in word)))
            logs.append(electric_trace(word, slots, slots[0]))
            guard_loads.append((w[guard], w[private]))
            m = resident_spectrum(
                tuple(range(6)),
                owners,
                bonds,
                schedule=schedule,
                refinements=tuple((x,) for x in word),
            )
            material.append([p for law in m for p in law])
    total = len(fine)
    counts = Counter(guard_loads)
    table = [[counts[a, b] for b in range(3)] for a in range(3)]
    assert total == 132 and table == [[1, 5, 0], [10, 100, 10], [0, 5, 1]]

    tree, donors = compensation_tree(at, owners, bonds)
    fields = {t: compensate(t[1], owners, tree, donors) for t in set(tags)}

    # Fine multiplicity only contributes log(5) times a sum of single-guard
    # indicators. Removing it leaves the integer sufficient for exact LP bounds.
    def binary_score(v):
        a, b = v
        n = counts[v] // (5 ** (int(a == 1) + int(b == 1)))
        assert n in (1, 2, 4) and counts[v] == n * 5 ** (int(a == 1) + int(b == 1))
        return -(n.bit_length() - 1)

    score = Matrix([binary_score(v) for v in guard_loads])
    reference = ones(total, 1) / total
    singles = Matrix.vstack(*(indicator([w[i] for w in fine]) for i in range(6)))
    fixed = singles.col_join(indicator(tags))
    groups = {}
    for tag, trace in zip(tags, logs, strict=True):
        assert groups.setdefault(tag, trace) == trace
    meters = Matrix(material).T
    assert singles.col_join(meters).rank() == singles.rank()
    low, _ = endpoint(fixed, fixed * reference, score, 1)
    high, _ = endpoint(fixed, fixed * reference, score, -1)
    base = score.dot(reference)
    # Reweight actual openings. Never alter the operation, the birth signs, or a
    # sharp electric history. Both corners have an extreme and a charge-matched single.
    shift = []
    for w, (pair, _) in zip(fine, tags, strict=True):
        values = (w[guard], w[private])
        delta = 0
        for sign, levels in [(0, (0, 4)), (1, (6, 5))]:
            if pair == (sign, sign) and all(v in levels for v in values):
                delta = -1 if values[0] == values[1] else 1
        shift.append(delta)
    delta = Matrix(shift) / total
    assert min(reference + delta) >= 0 and min(reference - delta) >= 0
    assert (
        fixed * delta == 0 * fixed * reference
        and meters * delta == 0 * meters * reference
    )
    step = score.dot(delta)
    assert step == Q(1, 66)
    assert (low - base, high - base) == (Q(-1, 22), step)
    # Recompute modular reporting after retaining both birth signs. Inside each
    # such group the permitted guard stocks are independent, including both controls.
    for pair in set(tag[0] for tag in tags):
        panel = Counter(
            v for tag, v in zip(tags, guard_loads, strict=True) if tag[0] == pair
        )
        x = Counter()
        y = Counter()
        for (a, b), n in panel.items():
            x[a] += n
            y[b] += n
        assert all(
            panel[a, b] * sum(panel.values()) == x[a] * y[b] for a, b in product(x, y)
        )

    def table_for(sh):
        out = [[0] * 3 for _ in range(3)]
        for (a, b), weight in zip(guard_loads, sh, strict=True):
            out[a][b] += int(total * weight)
        return out

    assert table_for(reference + delta) == [[0, 6, 0], [11, 98, 11], [0, 6, 0]]
    assert table_for(reference - delta) == [[2, 4, 0], [9, 102, 9], [0, 4, 2]]

    # Ordinary control. Weight the opening preparations by the expected energy of their
    # twelve independently readable bond meters. Prove the cross ratio for every tilt:
    # equality of the convolution of energy histograms is a polynomial identity.
    costs = [
        sum(
            p * (KAPPA * k + j)
            for p, (k, j) in zip(ms, OUTCOMES * len(bonds), strict=True)
        )
        for ms in material
    ]

    def convolution(left, right):
        out = Counter()
        for a, n in left.items():
            for b, m in right.items():
                out[a + b] += n * m
        return out

    crosses = []
    for a, b in ((0, 4), (6, 5)):

        def levels(i, j):
            return Counter(
                e
                for e, f in zip(costs, fine, strict=True)
                if (f[guard], f[private]) == (i, j)
            )

        diag = convolution(levels(a, a), levels(b, b))
        off = convolution(levels(a, b), levels(b, a))
        assert diag == Counter({e: 2 * n for e, n in off.items()})
        crosses.append(
            dict(
                levels=[a, b],
                diagonal_energy_sum_histogram={
                    str(e): n for e, n in sorted(diag.items())
                },
                off_diagonal_energy_sum_histogram={
                    str(e): n for e, n in sorted(off.items())
                },
            )
        )
    # Move the private guard across its booked edge to the hub, adjacent to the
    # shared guard. Only the eight altered sharp openings enter a contrast.
    panels = []
    for route in ((schedule[0],), (schedule[0], schedule[0])):
        values = [Q(0)] * (4 * len(bonds))
        for word, weight in zip(fine, delta, strict=True):
            if weight == 0:
                continue
            acquisition = resident_spectrum(
                tuple(range(6)),
                owners,
                bonds,
                schedule=schedule,
                refinements=tuple((x,) for x in word),
                exchanges=route,
            )
            for i, v in enumerate(p for local in acquisition for p in local):
                values[i] += Q(weight) * v
        changed = {}
        for n, bond in enumerate(bonds):
            v = values[4 * n : 4 * n + 4]
            if any(v):
                contrast = sum(p * k for p, (k, j) in zip(v, OUTCOMES, strict=True))
                parity = sum(p * j for p, (k, j) in zip(v, OUTCOMES, strict=True))
                changed[bond] = (contrast, parity)
        panels.append(changed)
    assert panels == [{schedule[1]: (Q(1, 33), Q(1, 66))}, {}]

    # Separate ordinary calibration uses pure products, independent of the mixed source.
    # One vacancy/upper or lower/double contact costs 8+1/2 compared with like stocks.
    def contact(a, b):
        swap = swap_term(a, b)
        parity = Q(int((swap.left, swap.right, swap.flux) != (a, b, 0)), 2)
        return KAPPA * (load(a) - load(b)) ** 2 + parity

    gaps = [
        contact(a, b) + contact(b, a) - contact(a, a) - contact(b, b)
        for a, b in [(0, 4), (6, 5)]
    ]
    expected = sum(gaps) / total
    c, p = panels[0][schedule[1]]
    assert gaps == [17, 17] and expected == KAPPA * c + p == Q(17, 66)
    # All twelve material meters agree before joining and after returning.
    # Complete the differential energy ledger in two ways consistent with
    # the same recorded contact measurements. These are model completions of
    # the measured means, not measurements of an unrecorded work reservoir.
    regional = [Q(0), KAPPA * c + p, Q(0)]
    transfers = [after - before for before, after in zip(regional, regional[1:])]
    assert transfers == [Q(17, 66), Q(-17, 66)]
    enclosed_source = {}
    for model, fraction_supplied_inside in (("external_work", 0), ("enclosed_work_store", 1)):
        store = [Q(0)]
        for transfer in transfers:
            store.append(store[-1] - fraction_supplied_inside * transfer)
        enclosed_source[model] = list(map(str, (v + w for v, w in zip(regional, store, strict=True))))
    assert enclosed_source == {"external_work": ["0", "17/66", "0"],
                               "enclosed_work_store": ["0", "0", "0"]}
    return dict(
        manifests=st.MANIFESTS,
        owners=owners,
        guard_owners=[owners[guard], owners[private]],
        reference_counts=table,
        positive_counts=table_for(reference + delta),
        negative_counts=table_for(reference - delta),
        prepared_words=total,
        electric_and_sign_classes=len(groups),
        material_outcomes=meters.rows,
        compensator_candidates=donors,
        initial_squared_flux_range=[min(fields.values()), max(fields.values())],
        charge_in_units_log2=str(step),
        fixed_material_cost_cross_ratios=crosses,
        late_primary_quiet_with_single_stock_surroundings=True,
        sharp_range_in_units_log2=[str(low - base), str(high - base)],
        sign_conditioned_connected_charge=0,
        sharp_field_and_collar_law_equal=True,
        touching_material_energy_contrast=0,
        joined_contact=dict(
            transport=list(schedule[0]),
            interaction_seam=list(schedule[1]),
            load_squared_difference=str(c),
            odd_probability_difference=str(p),
            ordinary_cross_gaps=list(map(str, gaps)),
            held_energy_difference=str(expected),
            other_eleven_bonds_unchanged=True,
            returned_difference="0",
            material_energy_changes_join_then_return=list(map(str, transfers)),
            conditional_enclosed_energy_contrasts=enclosed_source,
        ),
    )
