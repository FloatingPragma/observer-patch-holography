"""Exact record calculations for a seam with contrast memory and a matter payload."""

from fractions import Fraction
from itertools import combinations, product
import json

import sympy as sp

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.executable_model.carrier import CELL_SEAMS


CHARGES = (2, -3)
PAYLOAD_DIM = 5
KAPPA = 8
VACANT, WEAK_UP, WEAK_DOWN, DOUBLE = 0, 4, 5, 6
LOADS = (0, 1, 1, 1, 1, 1, 2)
PORT_CHARGES = (0, 2, 2, 2, -3, -3, -6)


def write_support(a, b, left, right):
    """The two written basis indices, each with coefficient 1/sqrt(2)."""
    return {
        (coin, a - b, law.native_event(a, b, coin), left, right)
        for coin in (0, 1)
    }


def echo_and_transfer():
    columns = list(product(range(3), range(3), range(PAYLOAD_DIM), range(PAYLOAD_DIM)))
    seen = set()
    for a, b, left, right in columns:
        image = write_support(a, b, left, right)
        reversed_image = {(coin, -d, loads, y, x) for coin, d, loads, x, y in image}
        assert reversed_image == write_support(b, a, right, left)
        assert len(image) == 2 and seen.isdisjoint(image)
        assert all(d**2 == (a - b)**2 for _, d, _, _, _ in image)
        seen.update(image)

    # At a pi dwell the contrast energy has even integral spectrum. The
    # exchange projector has eigenvalues 0 and 1, giving the full swap.
    assert all(KAPPA * (a - b)**2 % 2 == 0 for a, b in law.SRC)
    return {
        "ports_levels_each": 3 * PAYLOAD_DIM,
        "collar_levels": 1 + len(law.LABELS),
        "blank_columns_verified": len(columns),
        "distinct_written_indices": len(seen),
        "pi_dwell_operator": "full endpoint swap",
        "original_stock_arrival": "1",
        "shared_entangled_receiver_acceptance": {
            "original_stock": "1",
            "independent_replacement": str(Fraction(1, PAYLOAD_DIM**2)),
        },
    }


def charged_write(left, right):
    """Seven-level write on a port pair with a weak-determinant double load."""
    a, b = LOADS[left], LOADS[right]
    written = {}
    for coin in (0, 1):
        load_out = law.native_event(a, b, coin)
        if a == b:
            written[(coin, 0, left, right)] = sp.sqrt(2) / 2
        elif {left, right} == {VACANT, DOUBLE}:
            assert load_out == (1, 1)
            written[(coin, a - b, WEAK_UP, WEAK_DOWN)] = sp.Rational(1, 2)
            written[(coin, a - b, WEAK_DOWN, WEAK_UP)] = -sp.Rational(1, 2)
        else:
            slots = {a: left, b: right}
            written[(coin, a - b, slots[load_out[0]], slots[load_out[1]])] = sp.sqrt(2) / 2
    return written


def charged_double_echo():
    seen = set()
    for left, right in product(range(len(LOADS)), repeat=2):
        written = charged_write(left, right)
        reversed_write = {
            (coin, -d, *((y, x) if d == 0 else (x, y))): amplitude
            for (coin, d, x, y), amplitude in written.items()
        }
        assert reversed_write == charged_write(right, left)
        assert seen.isdisjoint(written) and sum(a**2 for a in written.values()) == 1
        for coin, d, x, y in written:
            assert d == LOADS[left] - LOADS[right]
            assert (LOADS[x], LOADS[y]) == law.native_event(LOADS[left], LOADS[right], coin)
            assert PORT_CHARGES[x] + PORT_CHARGES[y] == PORT_CHARGES[left] + PORT_CHARGES[right]
        seen.update(written)

    singlet = sp.Matrix([0, 1, -1, 0])
    for pauli in (sp.Matrix([[0, 1], [1, 0]]), sp.diag(1, -1)):
        diagonal_action = sp.kronecker_product(pauli, sp.eye(2)) + sp.kronecker_product(sp.eye(2), pauli)
        assert diagonal_action * singlet == sp.zeros(4, 1)
    return {
        "port_levels": len(LOADS),
        "port_load_subspace_dimensions": [LOADS.count(n) for n in range(3)],
        "double_load_charge": PORT_CHARGES[DOUBLE],
        "blank_columns_verified": len(LOADS)**2,
        "seam_dimension_including_memory": len(LOADS)**2 * (1 + len(law.LABELS)),
    }


def common_write_symmetries():
    """Solve for all common on-site load-preserving infinitesimal write symmetries."""
    identity = sp.eye(PAYLOAD_DIM)
    wedge = sp.zeros(PAYLOAD_DIM**2, 1)
    up, down = WEAK_UP - 1, WEAK_DOWN - 1
    wedge[PAYLOAD_DIM * up + down] = 1
    wedge[PAYLOAD_DIM * down + up] = -1

    hermitian = [identity[:, p] * identity[p, :] for p in range(PAYLOAD_DIM)]
    for p, q in combinations(range(PAYLOAD_DIM), 2):
        forward = identity[:, p] * identity[q, :]
        hermitian.extend((forward + forward.T, sp.I * (forward - forward.T)))
    residuals = [(sp.kronecker_product(h, identity) + sp.kronecker_product(identity, h)) * wedge for h in hermitian]
    # The vacuum phase is fixed. The independent double-load phase multiplies the wedge.
    residuals.append(-wedge)
    constraints = sp.Matrix.hstack(*(r.applyfunc(sp.re).col_join(r.applyfunc(sp.im)) for r in residuals))
    basis = constraints.nullspace()
    assert len(basis) == 13 and constraints.cols == 26
    scalar = sp.Matrix([1] * PAYLOAD_DIM + [0] * (len(hermitian) - PAYLOAD_DIM) + [2])
    assert constraints * scalar == sp.zeros(constraints.rows, 1)
    # A fixed-load maximally entangled reference reads a one-stock turn up to its scalar.
    visible = sp.Matrix.hstack(*(column - column[0] * scalar for column in basis))
    assert visible[:-1, :].rank() == 12
    return {
        "common_write_symmetry_tangent_dimension": len(basis),
        "fixed_load_scalar_dimension": 1,
        "reference_visible_common_symmetry_dimension": visible[:-1, :].rank(),
    }


def outcome_weights(state, effects):
    weights = {name: sp.simplify(sp.trace(effect * state)) for name, effect in effects.items()}
    assert sp.simplify(sum(weights.values()) - sp.trace(state)) == 0
    return {name: str(weight) for name, weight in weights.items()}


def parking_word_charge(left, right):
    """Phase exponent for inverse broadcast, park, broadcast, return."""
    phase = -(left + right)
    stored = left
    left = 0  # The acted-on end now holds the inactive vacuum stock.
    phase += left + right
    left = stored
    return (left, right, 0), phase


def phase_records():
    # This two-dimensional subspace keeps a colour stock and a weak stock,
    # with one load on each port. A phase common to both paths cancels.
    swap = sp.Matrix([[0, 1], [1, 0]])
    identity = sp.eye(2)
    contact = (1 - sp.I) * (identity + sp.I * swap) / 2
    launch = sp.diag(1, 0)
    live = contact * launch * contact.H
    copies = {"colour_at_a": launch * live * launch, "weak_at_a": (identity - launch) * live * (identity - launch)}
    total_charge = sum(CHARGES)
    relative_charge = CHARGES[1] - CHARGES[0]
    common_turn = sp.expand_complex(sp.exp(sp.I * sp.pi * total_charge / 5)) * identity
    addressed_turn = sp.diag(1, sp.exp(sp.I * sp.pi * relative_charge / 5))
    ordered = {"ordered_return": contact * launch * contact.H, "ordered_swap": identity - live}
    for code_stock in (1, WEAK_UP):
        assert {d for _, d, _, _ in charged_write(code_stock, VACANT)} == {1}
        assert {d for _, d, _, _ in charged_write(VACANT, code_stock)} == {-1}
    arms = {
        "idle": (identity, live),
        "common_turn_pi_over_5": (common_turn, live),
        "one_end_turn_pi_over_5": (addressed_turn, live),
        "one_end_turn_after_shared_load_contrast_copy": (addressed_turn, live),
        "one_end_turn_after_endpoint_copy": (addressed_turn, sum(copies.values(), sp.zeros(2))),
    }
    records = {name: outcome_weights(turn * state * turn.H, ordered) for name, (turn, state) in arms.items()}
    assert records == {
        "idle": {"ordered_return": "1", "ordered_swap": "0"},
        "common_turn_pi_over_5": {"ordered_return": "1", "ordered_swap": "0"},
        "one_end_turn_pi_over_5": {"ordered_return": "0", "ordered_swap": "1"},
        "one_end_turn_after_shared_load_contrast_copy": {"ordered_return": "0", "ordered_swap": "1"},
        "one_end_turn_after_endpoint_copy": {"ordered_return": "1/2", "ordered_swap": "1/2"},
    }
    copy_records = {
        name: outcome_weights(addressed_turn * state * addressed_turn.H, ordered) for name, state in copies.items()
    }
    assert all(weights == {"ordered_return": "1/4", "ordered_swap": "1/4"} for weights in copy_records.values())
    parity = {"even": (identity + swap) / 2, "odd": (identity - swap) / 2}
    positive = sp.diag(1, sp.exp(sp.I * sp.pi * relative_charge / 10))
    signed = {
        "plus_pi_over_10": outcome_weights(positive * live * positive.H, parity),
        "minus_pi_over_10": outcome_weights(positive.H * live * positive, parity),
        "common_or_idle": outcome_weights(live, parity),
        "endpoint_copy": outcome_weights(sum(copies.values(), sp.zeros(2)), parity),
    }
    assert signed["plus_pi_over_10"] == {"even": "1", "odd": "0"}
    assert signed["minus_pi_over_10"] == {"even": "0", "odd": "1"}
    assert signed["common_or_idle"] == signed["endpoint_copy"] == {"even": "1/2", "odd": "1/2"}
    colour_weak, cw = parking_word_charge(*CHARGES)
    weak_colour, wc = parking_word_charge(*reversed(CHARGES))
    assert colour_weak == (*CHARGES, 0) and weak_colour == (*reversed(CHARGES), 0)
    phase_from_parking = sp.diag(1, sp.exp(sp.I * sp.pi * (wc - cw) / 5))
    parked = outcome_weights(phase_from_parking * live * phase_from_parking.H, ordered)
    assert parked == records["one_end_turn_pi_over_5"]
    return {"return_and_swap": records, "copy_and_terminal_joint": copy_records, "signed_parity": signed,
            "reversible_parking_word_pi_over_5": parked}


def one_cell_binding():
    edges = {tuple(sorted(edge)) for edge in CELL_SEAMS}
    ports = sorted({p for edge in edges for p in edge})
    assert len(ports) == 12 and len(edges) == 30
    separated = set(combinations(ports, 2)) - edges
    out_columns = dict.fromkeys(edges, 0)
    out_rows = dict.fromkeys(separated, 0)
    inside = dict.fromkeys(edges, 0)
    for pair in edges:
        for edge in edges:
            if len(set(pair) & set(edge)) != 1:
                continue
            # Exchanging an occupied port and a vacant port swaps which is occupied.
            target = tuple(sorted(set(pair) ^ set(edge)))
            if target in edges:
                inside[pair] += 1
            else:
                out_columns[pair] += 1
                out_rows[target] += 1

    degree = {p: sum(p in edge for edge in edges) for p in ports}
    assert set(degree.values()) == {5}
    peak_boundary = max(degree[a] + degree[b] - 2 for a, b in edges)
    inside_bound = Fraction(peak_boundary + max(inside.values()), 2) + 1
    coupling_squared = Fraction(max(out_columns.values()) * max(out_rows.values()), 4)
    # The diagonal agreement energy has 8 unequal seams for adjacent
    # two-load records and 10 for separated records.
    gap = KAPPA * 2 - inside_bound
    loss_bound = 4 * coupling_squared / gap**2
    assert gap > 0 and loss_bound == Fraction(16, 81)
    return {
        "occupied_pair_records": len(edges),
        "separated_records": len(separated),
        "max_moves_within_pair_records": max(inside.values()),
        "max_moves_out_of_one_pair_record": max(out_columns.values()),
        "max_moves_into_one_separated_record": max(out_rows.values()),
        "pair_exchange_block_upper_bound": str(inside_bound),
        "cross_block_squared_norm_upper_bound": str(coupling_squared),
        "first_read_quiet_upper_bound": str(loss_bound),
        "first_read_pair_lower_bound": str(1 - loss_bound),
    }


def one_cell_spatial_channel():
    ports = range(12)
    identity = sp.eye(len(ports))
    adjacency = sp.zeros(len(ports))
    mean = sp.zeros(len(ports))
    free = sp.zeros(len(ports))
    for left, right in CELL_SEAMS:
        adjacency[left, right] = adjacency[right, left] = 1
        endpoint_swap = identity.copy()
        endpoint_swap.row_swap(left, right)
        contrast = sp.zeros(len(ports))
        contrast[left, left] = contrast[right, right] = 1
        free += (identity - endpoint_swap) / 2 + KAPPA * contrast
        comparison = identity.copy()
        for start, stocks in ((left, (WEAK_UP, VACANT)), (right, (VACANT, WEAK_UP))):
            written = charged_write(*stocks)
            comparison[left, start] = sum(a**2 for (_, _, x, _), a in written.items() if LOADS[x] == 1)
            comparison[right, start] = sum(a**2 for (_, _, _, y), a in written.items() if LOADS[y] == 1)
        mean += comparison - identity

    laplacian = 5 * identity - adjacency
    assert 2 * mean == -laplacian and free + mean == 5 * KAPPA * identity
    spectrum = laplacian.charpoly()
    x = spectrum.gen
    assert sp.expand(spectrum.as_expr() - x * (x - 6)**5 * ((x - 5)**2 - 5)**3) == 0
    two_hops = adjacency**2
    antipodes = sp.Matrix(len(ports), len(ports), lambda p, q: int(p != q and adjacency[p, q] == two_hops[p, q] == 0))
    assert all(sum(antipodes.row(p)) == 1 for p in ports)
    slow = (identity - antipodes + (adjacency - adjacency * antipodes) / sp.sqrt(5)) / 4
    assert sp.trace(slow) == 3 and all(entry != 0 for entry in slow)
    assert (slow**2 - slow).applyfunc(sp.simplify).is_zero_matrix
    assert (laplacian * slow - (5 - sp.sqrt(5)) * slow).applyfunc(sp.simplify).is_zero_matrix

    bright = 2 * slow[:, 0]
    assert (bright.T * bright).applyfunc(sp.simplify)[0] == 1
    local_turn = identity.copy()
    local_turn[0, 0] = -1
    leakage = (identity - slow) * local_turn * bright
    loss = sp.simplify((leakage.T * leakage)[0])
    routes = {0: ()}
    oriented_edges = CELL_SEAMS + tuple((right, left) for left, right in CELL_SEAMS)
    while len(routes) < len(ports):
        next_routes = routes.copy()
        for left, right in oriented_edges:
            if left in routes and right not in next_routes:
                next_routes[right] = (*routes[left], (left, right))
        assert len(next_routes) > len(routes)
        routes = next_routes
    compensated_turn = identity.copy()
    for port, route in routes.items():
        permutation = identity.copy()
        for left, right in route:
            permutation.row_swap(left, right)
        assert permutation[port, 0] == 1
        compensated_turn = permutation * local_turn * permutation.T * compensated_turn
    assert loss == sp.Rational(3, 4) and compensated_turn == -identity
    return {
        "fair_write_mean": "-L/2 from 30 addressed outcome maps",
        "all_open_free_generator_on_carried_code": "(L/2 + 40 I) tensor I_5",
        "slow_spatial_rank": int(sp.trace(slow)),
        "slow_laplacian_eigenvalue": str(5 - sp.sqrt(5)),
        "nonzero_slow_projector_entries": len(ports)**2,
        "pi_bare_one_address_bright_band_leakage": str(loss),
        "compensated_turn_routed_addresses": len(routes),
        "pi_compensated_every_address_band_leakage": "0",
    }


def strict_wedge_history(initial, requests, priority):
    loads = initial.copy()
    written = {}
    tape = []
    for edge in requests:
        ready = {pair for pair in requests if pair not in written and abs(loads[pair[0]] - loads[pair[1]]) == 2}
        if edge not in ready:
            tape.append([list(edge), "quiet"])
            continue
        if priority and edge != min(ready, key=priority.index):
            tape.append([list(edge), "deferred"])
            continue
        left, right = edge
        a, b = loads[left], loads[right]
        assert law.native_event(a, b, 0) == law.native_event(a, b, 1) == (1, 1)
        loads[left], loads[right] = 1, 1
        written[edge] = a - b
        assert a**2 + b**2 - loads[left]**2 - loads[right]**2 == 2
        tape.append([list(edge), "committed"])
    assert all(abs(loads[a] - loads[b]) != 2 for a, b in requests)
    return {"attempts": tape, "terminal_loads": list(loads.values()),
            "written_collars": [[list(edge), d] for edge, d in sorted(written.items())]}


def strict_wedge_agreement():
    wedge = ((0, 1), (0, 10))
    assert all(edge in CELL_SEAMS for edge in wedge) and (1, 10) not in CELL_SEAMS
    wedge_ports = (0, 1, 10)
    fork = dict(zip(wedge_ports, (2, 0, 0), strict=True))
    orders = (wedge, wedge[::-1])
    unguarded = [strict_wedge_history(fork, order, ()) for order in orders]
    guarded = [strict_wedge_history(fork, order, wedge) for order in orders]
    assert unguarded[0]["written_collars"] != unguarded[1]["written_collars"]
    sharp_words = list(product(range(3), repeat=3))
    for word in sharp_words:
        initial = dict(zip(wedge_ports, word, strict=True))
        for priority in orders:
            a, b = (strict_wedge_history(initial, order, priority) for order in orders)
            assert a["terminal_loads"] == b["terminal_loads"] and a["written_collars"] == b["written_collars"]
    return {
        "sharp_wedge_words_checked": len(sharp_words),
        "orders_and_priorities_per_word": 4,
        "unguarded_fork_tapes_and_terminal_records": unguarded,
        "unguarded_terminal_record_total_variation": "1",
        "fixed_priority_fork_tapes_and_terminal_records": guarded,
        "fixed_priority_terminal_record_total_variation": "0",
    }


def run():
    two_code_charges = sorted({a + b for a, b in product(CHARGES, repeat=2)})
    assert 0 not in two_code_charges
    return {
        "compact_port_control": {
            "single_invariant_load_values_max_on_five_levels": 2,
            "two_unit_input_charge_with_singlet_vacancy_and_double": 0,
            "balanced_two_code_stock_charges": two_code_charges,
        },
        "echo_and_transfer": echo_and_transfer(),
        "charged_double_echo": charged_double_echo(),
        "common_write_symmetry_comparison": common_write_symmetries(),
        "prescribed_phase_readout": phase_records(),
        "free_one_cell_binding": one_cell_binding(),
        "spatial_channel_and_one_address_turn": one_cell_spatial_channel(),
        "strict_wedge_agreement": strict_wedge_agreement(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
