"""Joint source, signed aperture and ordinary clock records on the passive strand."""

import argparse
from collections import deque
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy import sparse
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh, expm_multiply

from model.candidate_laws.interval_echo import candidate
from model.experiments.interval_echo_consensus.signed_effects import fixed_pointer
from model.experiments.material_inertia.pair_spectrum.native_source_probe import (
    physical,
)

from ..critical_emission.charge_open_tag.measure import signed_pointer
from ..critical_emission.cycle_energy.interface_tag.measure import pointer_columns
from ..extended_decay import preparation as prepare
from ..extended_decay import weak_strand as strand
from ..joined_decay.measure import core_pulse
from ..passive_decay.material import columns, commission, edge
from ..passive_decay.measure import compare_records, hamiltonians
from ..passive_decay.readers import circuit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
PERIOD = 256
LABELS = 131_072
DWELL = np.pi / 64
WAIT = 32
STAMPED = (0, WAIT)
POWER_TAPS = 512
NUMERICAL_ALLOWANCE = 4e-10
SIGNS = (-1, 0, 1)
CLOCK_LABELS = ("zero", "affordable_loss", "other_phase", "cold_reference_refusal")


def receiver_mount(n):
    board, dimers, heads, _ = strand.ring_layout(n, True, False)
    owner = {p: j for j, pair in enumerate(dimers) for p in pair}
    for width in range(2, n):
        first = len(dimers) - width
        eligible = [
            (outside, inside)
            for outside in owner
            for inside in board.neighbours[outside]
            if inside in owner
            and 3 <= owner[outside] < first <= owner[inside] < len(dimers) - 1
            and board.degree[outside] == 5
            and edge(outside, inside) not in heads
        ]
        if eligible:
            crossing = min(eligible, key=lambda x: edge(*x))
            outside, inside = (owner[p] for p in crossing)
            return board, dimers, heads, width, crossing, outside, inside
    raise ValueError("No native previously idle receiving contact")


def meter_routes(board, dimers, heads, crossing, outside, inside):
    active = set(sum(dimers, ()))
    used = set()
    forbidden = set(heads) | {edge(*crossing)}
    records = []
    for dimer in (dimers[inside], dimers[outside]):
        for cross in range(board.n):
            if cross in active | used or board.degree[cross] != 5:
                continue
            neighbors = sorted(
                p
                for p in board.neighbours[cross]
                if p // 12 == cross // 12
                and p not in active | used
                and board.degree[p] == 5
            )
            for park, interaction in product(neighbors, repeat=2):
                if park == interaction:
                    continue
                previous = {interaction: None}
                queue = deque([interaction])
                while queue:
                    here = queue.popleft()
                    for q in sorted(board.neighbours[here]):
                        if (
                            q in previous
                            or q in {park, cross}
                            or q in active - set(dimer)
                            or q in used
                            or edge(here, q) in forbidden
                        ):
                            continue
                        previous[q] = here
                        queue.append(q)
                if set(dimer) <= previous.keys():
                    break
            else:
                continue
            break
        else:
            raise ValueError(f"No neutral reference can visit {dimer}")
        routes = []
        for target in dimer:
            path = [target]
            while path[-1] != interaction:
                path.append(previous[path[-1]])
            physical.validate_route(board, path, park, cross)
            routes.append(path)
        used.update((park, cross, interaction))
        records.append(
            dict(park=park, cross=cross, interaction=interaction, paths=routes)
        )
    return records


def commissioning(board, dimers, heads, crossing, mounts):
    reserved = {edge(*crossing)}
    for mount in mounts:
        reserved.update(
            edge(*connection)
            for connection in (
                (mount["park"], mount["cross"]),
                (mount["interaction"], mount["cross"]),
                *(pair for path in mount["paths"] for pair in zip(path, path[1:])),
            )
        )
    assert not reserved & set(heads)
    physical_stock = commission(board, dimers, heads)
    law = candidate.native_law
    unit = np.eye(law.DIM)[:, law.SRC.index((1, 1))]
    idle_memory_column = law.echo() @ unit
    np.testing.assert_allclose(law.echo() @ idle_memory_column, unit, atol=3e-15)
    blank = set(edge(*pair) for pair in dimers)
    first = {a: b for a, b in dimers}
    active = set(sum(dimers, ()))
    restores = []
    for a, b in sorted(reserved - blank):
        if {a, b} & active:
            swaps = [(p, first[p]) for p in (a, b) if p in first]
            # The sharp material preparation has one hole on each first rail.
            # Temporarily put 11 on a quiet collar before undoing its idle write.
            restores.append(dict(before=swaps, echo=[a, b], after=swaps[::-1]))
    tape = json.dumps(restores, separators=(",", ":"), sort_keys=True).encode("ascii")
    return dict(
        reserved_blank_edges=sorted(reserved),
        commissioning=physical_stock,
        restore_quiet_heads=restores,
        complete_preparation_digest=sha256(
            physical_stock["digest"].encode("ascii") + tape
        ).hexdigest(),
    )


def load_words(count, outgoing, incoming, q):
    if q == 0:
        occ, _ = strand.fields(count)
        return np.stack((occ, 1 - occ), axis=2).reshape(len(occ), 2 * count)
    free = [i for i in range(count) if i not in (outgoing, incoming)]
    occ, _ = strand.fields(len(free))
    result = np.empty((len(occ), count, 2), dtype=int)
    result[:, free, 0] = occ
    result[:, free, 1] = 1 - occ
    result[:, outgoing] = (1 - q) // 2
    result[:, incoming] = (1 + q) // 2
    return result.reshape(len(result), 2 * count)


def sparse_generator(board, dimers, heads, loads, exchange, mesh=()):
    rails = list(sum(dimers, ()))
    rail_index = {p: i for i, p in enumerate(rails)}
    packed = loads @ (1 << np.arange(len(rails)))
    lookup = {word: i for i, word in enumerate(packed)}
    potential = (8 * loads**2) @ (6 - board.degree[rails])
    for (a, b), cost in heads.items():
        left = loads[:, rail_index[a]] if a in rail_index else 1
        right = loads[:, rail_index[b]] if b in rail_index else 1
        potential += cost * (1 - left * right)
    rows = []
    cols = []
    amplitudes = []
    for a, b, exchange_strength, contrast in (
        *((a, b, e, 8) for (a, b), e in zip(dimers, exchange, strict=True)),
        *((a, b, 1, 8) for a, b in mesh),
    ):
        ia, ib = rail_index[a], rail_index[b]
        unequal = np.flatnonzero(loads[:, ia] != loads[:, ib])
        swapped = packed[unequal] ^ (1 << ia) ^ (1 << ib)
        rows.extend(unequal.tolist())
        cols.extend(lookup[x] for x in swapped)
        amplitudes.extend([-exchange_strength / 2] * len(unequal))
        potential = potential.astype(float, copy=False)
        potential[unequal] += contrast + exchange_strength / 2
    off_diagonal = sparse.coo_matrix(
        (amplitudes, (rows, cols)), shape=(len(loads), len(loads))
    )
    return (off_diagonal + sparse.diags(potential)).tocsr()


def aperture_maps(words, dimers, crossing, outgoing, incoming):
    rails = list(sum(dimers, ()))
    a, b = [rails.index(p) for p in crossing]
    powers = 1 << np.arange(len(rails))
    balanced = words[0]
    unlike = balanced[:, a] != balanced[:, b]
    swapped = balanced.copy()
    swapped[:, [a, b]] = balanced[:, [b, a]]
    actual_q = swapped[:, 2 * incoming : 2 * incoming + 2].sum(axis=1) - 1
    complement = swapped[:, 2 * outgoing : 2 * outgoing + 2].sum(axis=1) - 1
    np.testing.assert_array_equal(actual_q + complement, np.zeros(len(swapped)))
    jumps = {}
    for q in (-1, 1):
        idx = np.flatnonzero(actual_q == q)
        assert len(idx) * 4 == len(balanced)
        lookup = {word: j for j, word in enumerate(words[q] @ powers)}
        targets = np.asarray([lookup[word] for word in swapped[idx] @ powers])
        assert np.unique(targets).size == len(words[q])
        jumps[q] = (targets, idx)
    return unlike, jumps


def opening_columns():
    """The measured short contact and its guard-matched inverse on all nine words."""
    t = Fraction(1, 64)
    word = [fixed_pointer.pulse("contact", 0, 1, t)]
    word += fixed_pointer.inverse(fixed_pointer.diagonal_word(0, 1, t))
    initial = np.eye(3**5)[:, [81 * a + 27 * b for a, b in product(range(3), repeat=2)]]
    after = physical.primitive(word, initial)
    expected = initial.astype(complex)
    for k, (a, b) in enumerate(product(range(3), repeat=2)):
        if a != b:
            expected[81 * a + 27 * b, k] = np.cos(DWELL / 2)
            expected[81 * b + 27 * a, k] = 1j * np.sin(DWELL / 2)
    np.testing.assert_allclose(after, expected, atol=3e-13, rtol=0)
    # The full meter table has a conserved neutral reference and preserves
    # the equal-total amplitudes, including 01 and 10 on this binary guide.
    exact_meter = pointer_columns()
    gauge = quadrature_columns()
    return dict(
        opening_word=[[kind, a, b, str(duration)] for kind, a, b, duration in word],
        pointer_tables=exact_meter,
        independent_regional_probe=gauge,
        opening_max_residual=float(np.max(abs(after - expected))),
    )


def quadrature_columns():
    data_words = tuple(product(range(3), repeat=2))
    initial = np.eye(3**5)[
        :, [81 * a + 27 * b + 9 * ((2 - a - b) % 3) + 6 for a, b in data_words]
    ]
    # Balancing rail is an audit reference; data and meter operations never
    # act on it. The ternary standards span different conserved sectors.
    h = fixed_pointer.neutral_basis(3, 4)
    plates = fixed_pointer.diagonal_word(
        0, 4, Fraction(8, 31)
    ) + fixed_pointer.diagonal_word(1, 4, Fraction(8, 31))
    records = []
    for mode in ("reciprocal_contact", "disconnected_plates"):
        for axis in ("even", "odd"):
            analyzer = (
                [fixed_pointer.pulse("reference", 4, 4, Fraction(1, 64))]
                if axis == "odd"
                else []
            )
            words = h + (plates if mode == "reciprocal_contact" else []) + analyzer
            final = physical.primitive(words + fixed_pointer.inverse(h), initial)
            paths = (6, 2)
            data_offsets = np.asarray(
                [81 * a + 27 * b + 9 * ((2 - a - b) % 3) for a, b in data_words]
            )
            pair = final[data_offsets[:, None] + paths, np.arange(9)[:, None]]
            preserved = np.zeros_like(final)
            preserved[data_offsets[:, None] + paths, np.arange(9)[:, None]] = pair
            np.testing.assert_allclose(final, preserved, atol=9e-13, rtol=0)
            np.testing.assert_allclose(pair[1], pair[3], atol=9e-13, rtol=0)
            probabilities = np.array(
                [
                    np.bincount(
                        3 * physical.WORDS[:, 3] + physical.WORDS[:, 4],
                        weights=abs(final[:, k]) ** 2,
                        minlength=9,
                    )
                    for k in range(final.shape[1])
                ]
            )
            if mode == "reciprocal_contact":
                q = np.asarray([a + b - 2 for a, b in data_words])
                phase = 260 * np.pi / 31 * q
                trig = np.cos if axis == "even" else np.sin
                np.testing.assert_allclose(
                    probabilities[:, 6], (1 + trig(phase)) / 2, atol=9e-13, rtol=0
                )
            else:
                expected = 1 if axis == "even" else 0.5
                np.testing.assert_allclose(probabilities[:, 6], expected, atol=9e-13)
            np.testing.assert_allclose(probabilities.sum(axis=1), 1, atol=3e-13)
            assert abs(probabilities[:, [0, 1, 3, 4, 5, 7, 8]]).max() < 1e-23
            records.append(
                dict(mode=mode, axis=axis, probabilities=probabilities.tolist())
            )
    return records


def receive_balance(aperture, complement):
    if aperture + complement != 0:
        raise ValueError("Independent signed records disagree")
    return aperture


def charge_records(words, width, outgoing, incoming, calibration):
    observed = {}
    for q, loads in words.items():
        left = loads[:, 2 * outgoing : 2 * outgoing + 2]
        right = loads[:, 2 * incoming : 2 * incoming + 2]
        outside = {
            signed_pointer(calibration, tuple(x)) + 1 for x in np.unique(left, axis=0)
        }
        inside = {
            signed_pointer(calibration, tuple(x)) + 1 for x in np.unique(right, axis=0)
        }
        assert len(outside) == len(inside) == 1
        complement, aperture = outside.pop(), inside.pop()
        physical_aperture = loads[:, -2 * width :].sum(axis=1) - width
        physical_exterior = loads[:, : -2 * width].sum(axis=1) - (
            loads.shape[1] // 2 - width
        )
        np.testing.assert_array_equal(physical_aperture, aperture)
        np.testing.assert_array_equal(physical_exterior, complement)
        assert receive_balance(aperture, complement) == q
        observed[q] = dict(
            aperture=aperture,
            complement=complement,
            entire_material_total=loads.shape[1] // 2,
            aperture_pointer_load=2,
            complement_pointer_load=2,
        )
    return observed


def native_cold_reference(board, dimers, heads, fixed, vector):
    links, local_phases = prepare.mount(board, dimers, heads)
    free = tuple(i for i in range(len(dimers)) if i not in fixed)
    frontier = set(free)
    tensor = vector.reshape((2,) * len(free))
    components = []
    for i in free:
        if i not in frontier:
            continue
        component = {i}
        queue = deque([i])
        while queue:
            port = queue.popleft()
            for q in sorted(frontier - component):
                if edge(port, q) in links:
                    component.add(q)
                    queue.append(q)
        frontier -= component
        dim = sorted(component)
        axes = [free.index(j) for j in dim]
        reduced = np.moveaxis(tensor, axes, range(len(dim))).reshape(2 ** len(dim), -1)
        basis, singular, _ = np.linalg.svd(reduced, full_matrices=False)
        assert abs(singular[0] - 1) < 2e-13
        assert np.linalg.norm(singular[1:]) < 2e-13
        canonical = basis[:, 0] * np.sign(basis[:, 0].sum())
        sublinks = {
            (dim.index(a), dim.index(b)): setting
            for (a, b), setting in links.items()
            if {a, b} <= component
        }
        err, counts = prepare.synthesize(canonical, sublinks)
        components.append(
            dict(
                dimers=[dimers[j] for j in dim],
                local_phases=[local_phases[j] for j in dim],
                preparation_error=err,
                native_gate_counts=counts,
            )
        )
    return components


def window(frac):
    frac = (frac + 0.5) % 1 - 0.5
    return (
        np.exp(1j * np.pi * (LABELS - 1) * frac)
        * np.sinc(LABELS * frac)
        / np.sinc(frac)
    )


def timing_effects(generator, last_port, cutoff):
    energies, frame = eigh(generator.toarray())
    gaps = energies - energies[0]
    assert max(gaps) < PERIOD / 2
    amplitude = frame.T @ ((1 - 2 * last_port) * frame[:, 0])
    grid_step = PERIOD / LABELS
    bins = np.arange(1, int(np.ceil(cutoff / grid_step))) * grid_step
    kernel = window((bins[:, None] - gaps[None, :]) / PERIOD) * amplitude
    zero = window(-gaps / PERIOD) * amplitude
    total = window((gaps[None, :] - gaps[:, None]) / PERIOD)
    total *= amplitude[:, None] * amplitude[None, :]
    affordable = (gaps > 1e-11) & (gaps <= cutoff)
    bright = np.linalg.norm(kernel[:, ~affordable], 2)
    dark = np.linalg.norm(kernel[:, affordable], 2) if affordable.any() else 0
    return SimpleNamespace(
        frame=frame,
        gaps=gaps,
        affordable=affordable,
        zero=zero,
        kernel=kernel,
        total=total,
        bright=bright,
        dark=dark,
        amplitude=amplitude,
    )


def observe(timing, stock, frame):
    coeff = np.einsum("ab,acw->bcw", frame, stock.reshape(4, 2, -1)) @ timing.frame
    total = np.sum(abs(coeff) ** 2, axis=(1, 2))
    silence = np.sum(abs(coeff @ timing.zero) ** 2, axis=1)
    light = np.sum(abs(coeff @ timing.kernel.T) ** 2, axis=(1, 2))
    vacuum = np.einsum("bci,ij,bcj->b", coeff, timing.total, coeff.conj()).real
    result = np.stack(
        (silence, light, vacuum - silence - light, total - vacuum), axis=1
    )
    assert result.min() > -3e-12
    np.testing.assert_allclose(result.sum(axis=1), total, atol=3e-13)
    return result


def record_intervals(scores, refusal):
    centers = np.concatenate([panel.ravel() for panel in scores.values()])
    failure = abs(float(centers.sum()) + refusal - 1)
    assert failure < NUMERICAL_ALLOWANCE
    assert centers.min() > -NUMERICAL_ALLOWANCE
    intervals = {
        q: np.stack(
            (
                np.maximum(0, x - NUMERICAL_ALLOWANCE),
                np.minimum(1, x + NUMERICAL_ALLOWANCE),
            ),
            axis=-1,
        ).tolist()
        for q, x in scores.items()
    }
    return dict(
        charge_clock_and_parent_centers={q: x.tolist() for q, x in scores.items()},
        charge_clock_and_parent_intervals=intervals,
        prep_refusal=refusal,
        smallest_raw_center=float(centers.min()),
        probability_total_error=failure,
    )


def bounds(hits, total, timing):
    observed = np.sqrt(max(hits - NUMERICAL_ALLOWANCE, 0))
    size = np.sqrt(total + NUMERICAL_ALLOWANCE)
    margin = (timing.bright + (1 - np.cos(DWELL / 2)) * timing.dark) * size
    lower = max(0, observed - margin)
    upper = np.sqrt(hits + NUMERICAL_ALLOWANCE) + margin
    return [float(lower**2), float(upper**2)]


def ground(generator):
    generator = centered(generator)
    _, frame = eigsh(
        generator, k=1, which="SA", tol=3e-14, v0=np.ones(len(generator.indptr) - 1)
    )
    return frame[:, 0]


def centered(generator):
    return generator - generator[0, 0] * sparse.eye(len(generator.indptr) - 1)


def core_upper(initial, core_frame):
    v = core_frame[:, -1]
    return (v[:, None] * (v @ initial.reshape(4, -1))).ravel()


def diagonal_energy(matrix, vectors):
    return np.einsum("ij,ij->j", vectors.conj(), matrix @ vectors).real


def commission_and_measure(n, calibration):
    board, dimers, heads, width, crossing, outgoing, incoming = receiver_mount(n)
    mounts = meter_routes(board, dimers, heads, crossing, outgoing, incoming)
    preparation = commissioning(board, dimers, heads, crossing, mounts)
    whole = {q: load_words(len(dimers), outgoing, incoming, q) for q in SIGNS}
    ledger = charge_records(whole, width, outgoing, incoming, calibration)
    separate = {q: load_words(n, outgoing - 3, incoming - 3, q) for q in SIGNS}
    all_rails = sum(dimers, ())
    rail_index = {p: j for j, p in enumerate(all_rails)}
    rail_set = set(all_rails[6:])
    strand_heads = {
        pair: e
        for pair, e in heads.items()
        if set(pair) & rail_set and not set(pair) & set(all_rails[:6])
    }
    shared = {
        pair: e
        for pair, e in heads.items()
        if len(set(pair) & rail_set) == 1 and set(pair) <= rail_index.keys()
    }
    levels, core_frame = eigh(hamiltonians(4)[0])
    parent_records = json.loads(
        (HERE.parent / "passive_decay/calibration.json").read_text()
    )["source_clocks"]
    core_energy_lower = np.array([r["gap"] - r["radius"] for r in parent_records])
    core_energy_upper = np.array([r["gap"] + r["radius"] for r in parent_records])
    source_levels = levels[1:] - levels[0]
    assert np.all(core_energy_lower < source_levels) and np.all(
        source_levels < core_energy_upper
    )
    loss_interval = [
        core_energy_lower[-1] - core_energy_upper[1],
        core_energy_upper[-1] - core_energy_lower[1],
    ]
    cutoff = min(loss_interval[0], core_energy_lower[-1] / 10)
    enrolled_clock = json.loads(
        Path(strand.__file__).with_name("strand_lines.json").read_text()
    )["compared"][str(n)]
    pulse = circuit(core_pulse(core_frame), 32)
    unlike, jumps = aperture_maps(whole, dimers, crossing, outgoing, incoming)
    restore = np.ones(len(unlike))
    restore[unlike] = np.cos(DWELL / 2)

    records = {}
    native_stock = None
    for name in ("native", "source_cut", "doubled_exchange"):
        two = int(name == "doubled_exchange") + 1
        exchange = (1,) * 3 + (two,) * n
        standard = {
            q: sparse_generator(
                board, dimers[3:], strand_heads, separate[q], (two,) * n
            )
            for q in SIGNS
        }
        timings = {
            q: timing_effects(standard[q], separate[q][:, -2], cutoff) for q in SIGNS
        }
        mount_heads = dict(heads)
        original_key = edge(dimers[2][1], dimers[3][0])
        if name == "source_cut":
            mount_heads[original_key] = 32
        shared_cost = sum(
            mount_heads[a, b]
            * (1 - whole[0][:, rail_index[a]] * whole[0][:, rail_index[b]])
            for a, b in shared
        )
        h = sparse_generator(board, dimers, mount_heads, whole[0], exchange)
        if name in ("native", "source_cut"):
            registered, _ = strand.constructed(dimers, board, heads, name)
            difference = (h - registered).tocoo()
            assert difference.nnz == len(whole[0]) and np.ptp(difference.data) == 0
        if name == "native":
            native_stock = ground(h)
            native_timings = timings
            for trace in enrolled_clock:
                assert (
                    abs(timings[0].gaps[trace["level"]] - trace["gap"])
                    < trace["radius"]
                )
            native_preparation = native_cold_reference(
                board, dimers, heads, (), native_stock
            )
        idle = ground(h) if name == "doubled_exchange" else native_stock
        active = (pulse @ idle.reshape(4, -1)).ravel()
        verified = core_upper(active, core_frame)
        start = np.column_stack((active, idle, verified))
        stop = expm_multiply(-1j * centered(h) * WAIT, start)
        banks = {}
        for time, vectors in zip(STAMPED, (start, stop), strict=True):
            groups = {}
            for label, vector in zip(
                ("pulse", "idle", "upper_inspected"), vectors.T, strict=True
            ):
                qstocks = {0: restore * vector}
                for q in (-1, 1):
                    dest, launch = jumps[q]
                    qstocks[q] = np.empty(len(whole[q]), complex)
                    qstocks[q][dest] = 1j * np.sin(DWELL / 2) * vector[launch]
                scores = {q: observe(timings[q], qstocks[q], core_frame) for q in SIGNS}
                no_open = observe(timings[0], vector, core_frame)
                bound = bounds(
                    scores[0][1:3, 1].sum(), scores[0][1:3].sum(), timings[0]
                )
                ref = (
                    1 - float(np.vdot(verified, verified).real)
                    if label == "upper_inspected"
                    else 0
                )
                charge_only = {q: float(scores[q].sum()) for q in SIGNS}
                orbital = strand.terminal_local(vector, n - 1, n)
                groups[label] = dict(
                    **record_intervals(scores, ref),
                    comparison_without_terminal_open_centers=no_open.tolist(),
                    joint_before_opening_light_bounds=bound,
                    all_parent_before_opening_light_bounds=bounds(
                        scores[0][:, 1].sum(), scores[0].sum(), timings[0]
                    ),
                    direct_aperture_calibration=charge_only,
                    local_end_read=orbital,
                    interaction_work_if_both_cross_heads_park=float(
                        -np.sum(shared_cost * abs(vector) ** 2)
                    ),
                )
            banks[time] = groups
        ival = {}
        for q, timing in timings.items():
            readable = np.flatnonzero(np.abs(timing.amplitude[1:]) > 0.02) + 1
            line = (
                int(readable[0])
                if readable.size
                else int(np.argmax(abs(timing.amplitude[1:]))) + 1
            )
            line_bin = round(timing.gaps[line] / (PERIOD / LABELS)) * PERIOD / LABELS
            effect = timing.amplitude[line] * window(
                (line_bin - timing.gaps[line]) / PERIOD
            )
            ival[q] = dict(
                affordable_lines=timing.gaps[timing.affordable].tolist(),
                bright_only_bound=float(timing.bright**2),
                line=float(timing.gaps[line]),
                finite_clock_label=line_bin,
                clock_acceptance_at_real_line=float(abs(effect) ** 2),
                native_cold_reference=native_cold_reference(
                    board,
                    dimers[3:],
                    strand_heads,
                    (outgoing - 3, incoming - 3) if q else (),
                    timing.frame[:, 0],
                ),
            )
        z = 1 - 2 * separate[0][:, 0]
        base = timings[0].frame[:, 0]
        injected = expm_multiply(-1j * WAIT * centered(standard[0]), z * base)
        distal = separate[0][:, -2] == 1
        known = float(
            np.sum(abs(injected[distal]) ** 2) - np.sum(abs(base[distal]) ** 2)
        )
        launch_energies = diagonal_energy(centered(h), start)
        records[name] = dict(
            banks=banks,
            clock_standards=ival,
            known_distal_orientation_contrast=known,
            ordinary_launch_work=(launch_energies - launch_energies[1]).tolist(),
            no_flight_work_drift=(
                diagonal_energy(centered(h), stop) - launch_energies
            ).tolist(),
            power=power_record(h, standard[0], whole[0], start, stop, name),
        )
    records["continuous_open"] = fully_open(
        board, dimers, heads, crossing, whole, native_timings, core_frame, pulse
    )
    return dict(
        dimers=dimers,
        opening_ports=crossing,
        opening_dimer_indices=[outgoing, incoming],
        width=width,
        mounts=mounts,
        independent_charge_ledger=ledger,
        native_joined_cold_preparation=native_preparation,
        preparation=preparation,
        parent_formation=(levels - levels[0]).tolist(),
        source_gap=float(levels[-1] - levels[2]),
        observed_source_clock_intervals=list(
            zip(core_energy_lower.tolist(), core_energy_upper.tolist())
        ),
        observed_smaller_loss_interval=loss_interval,
        positive_light_cutoff=cutoff,
        cases=records,
    )


def power_record(h, regional, loads, start, stop, name):
    local = sparse.kron(sparse.eye(8), centered(regional), format="csr")
    flux = 1j * (h @ local - local @ h)
    flux.eliminate_zeros()
    n = regional.shape[0]
    rows = np.arange(len(loads))
    exchange = 1 if name != "doubled_exchange" else 2
    independent = sparse.csr_matrix(
        (
            0.5j * exchange * (1 - loads[:, 4]) * (2 * loads[:, 6] - 1),
            (rows, rows ^ (n // 2)),
        ),
        shape=h.shape,
    )
    independent.eliminate_zeros()
    target = flux if name != "source_cut" else flux + independent
    residual = target - independent
    assert not residual.nnz or np.max(np.abs(residual.data)) < 3e-11
    transfers = diagonal_energy(local, stop) - diagonal_energy(local, start)
    if name == "source_cut":
        np.testing.assert_allclose(transfers, 0, atol=3e-10)
        return dict(
            endpoint_energy_increase=transfers.tolist(), midpoint_current_zero=True
        )
    step = WAIT / POWER_TAPS
    sample = expm_multiply(
        -1j * centered(h),
        start[:, :2],
        start=step / 2,
        stop=WAIT - step / 2,
        num=POWER_TAPS,
    )
    current = np.array([diagonal_energy(independent, vectors) for vectors in sample])
    active = np.sum(abs(sample[:, loads[:, 4] == 0, :]) ** 2, axis=1)
    bins = np.stack((active / 2 - current, 1 - active, active / 2 + current), axis=2)
    assert bins.min() > -2e-11
    np.testing.assert_allclose(bins.sum(axis=2), 1, atol=2e-12)
    integral = step * current.sum(axis=0)
    change = h @ independent - independent @ h
    second = h @ change - change @ h
    curvature = float(abs(second).sum(axis=1).max())
    interval = WAIT * step**2 * curvature / 24
    assert np.max(np.abs(integral - transfers[:2])) <= interval + 2e-10
    return dict(
        endpoint_energy_increase=transfers.tolist(),
        integrated_contact_power=integral.tolist(),
        midpoint_error_bound=interval,
        difference_lower_bound=float(integral[0] - integral[1] - 2 * interval),
        tapes=bins.tolist(),
    )


def fully_open(board, dimers, heads, crossing, whole, timings, core_frame, pulse):
    order = (0, -1, 1)
    rows = [whole[q] for q in order]
    words = np.concatenate(rows)
    bounds = np.cumsum([0, *(len(x) for x in rows)])
    blocks = {
        q: slice(a, b) for q, a, b in zip(order, bounds[:-1], bounds[1:], strict=True)
    }
    base = sparse_generator(board, dimers, heads, words, (1,) * len(dimers))
    h = sparse_generator(
        board, dimers, heads, words, (1,) * len(dimers), mesh=(crossing,)
    )
    bridge = h - base
    cold = ground(h)
    excited = np.concatenate(
        [(pulse @ cold[blocks[q]].reshape(4, -1)).ravel() for q in order]
    )
    witnessed = np.concatenate(
        [core_upper(excited[blocks[q]], core_frame) for q in order]
    )
    start = np.column_stack((excited, cold, witnessed))
    cut = dict(heads)
    cut[edge(dimers[2][1], dimers[3][0])] = 32
    h_cut = sparse_generator(
        board, dimers, cut, words, (1,) * len(dimers), mesh=(crossing,)
    )
    flight = {}
    for name, generator in (("open", h), ("source_cut", h_cut)):
        arrived = expm_multiply(-1j * WAIT * centered(generator), start)
        panels = {}
        for time, vectors in zip(STAMPED, (start, arrived), strict=True):
            records = {}
            for label, vector in zip(
                ("pulse", "idle", "upper_inspected"), vectors.T, strict=True
            ):
                projected = {
                    q: observe(timings[q], vector[blocks[q]], core_frame) for q in order
                }
                ref = (
                    1 - float(np.vdot(witnessed, witnessed).real)
                    if label == "upper_inspected"
                    else 0
                )
                records[label] = dict(
                    **record_intervals(projected, ref),
                    true_distal_first_rail=float(
                        np.sum(abs(vector[words[:, -2] == 1]) ** 2)
                    ),
                    bridge_off_work=float(-np.vdot(vector, bridge @ vector).real),
                )
            panels[time] = records
        flight[name] = panels
    return flight


def summary(panel):
    records = panel["cases"]
    native = records["native"]["banks"]
    control = records["source_cut"]["banks"][WAIT]
    excited = native[WAIT]["upper_inspected"]
    pulse = native[WAIT]["pulse"]
    idle = native[WAIT]["idle"]
    cut = control["upper_inspected"]
    launch = native[0]["upper_inspected"]
    cutoff = panel["source_gap"]
    assert cutoff > 0
    controls = (idle, cut, launch)
    verified_lower = excited["joint_before_opening_light_bounds"][0]
    excess = verified_lower - max(
        p["joint_before_opening_light_bounds"][1] for p in controls
    )
    against_marginal = verified_lower - max(
        p["all_parent_before_opening_light_bounds"][1] for p in controls
    )
    print(
        len(panel["dimers"]) - 3,
        "dimers, crossing",
        panel["opening_ports"],
        "light",
        sum(x[1] for x in excited["charge_clock_and_parent_centers"][0][1:3]),
        "same-remnant pre-opening excess",
        {
            "upper inspected": excess,
            "upper inspected relative to all control parents": against_marginal,
            "uninspected": pulse["joint_before_opening_light_bounds"][0]
            - max(
                p["joint_before_opening_light_bounds"][1]
                for p in (idle, control["pulse"], native[0]["pulse"])
            ),
        },
        "admitted",
        1 - excited["prep_refusal"],
        "pulse/cold body-energy increase",
        records["native"]["power"]["endpoint_energy_increase"][:2],
        "cut/detuned/aperture",
        records["doubled_exchange"]["known_distal_orientation_contrast"],
        [p["direct_aperture_calibration"] for p in (excited, idle)],
    )
    if (
        min(
            excess,
            against_marginal,
            records["native"]["power"]["difference_lower_bound"],
        )
        <= 0
    ):
        raise ArithmeticError(
            "The held passive source, light and control comparison failed"
        )


def run():
    residual = columns()
    reference = opening_columns()
    panels = [commission_and_measure(n, reference["pointer_tables"]) for n in (6, 8)]
    return dict(
        protocol_sha256=sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        source_sha256={
            p.relative_to(ROOT).as_posix(): sha256(p.read_bytes()).hexdigest()
            for p in (
                Path(__file__),
                Path(candidate.native_law.__file__),
                Path(strand.__file__),
                Path(strand.__file__).with_name("strand_lines.json"),
                HERE.parent / "passive_decay/calibration.json",
                Path(prepare.__file__),
                Path(fixed_pointer.__file__),
                Path(physical.__file__),
            )
        },
        native_head_columns_residual=residual,
        physical_readout=reference,
        clock=dict(
            period=PERIOD,
            labels=LABELS,
            dwell=DWELL,
            physical_wait=WAIT,
            clock_labels=CLOCK_LABELS,
            parent_levels=[0, 1, 2, 3],
            charge_by_receiver_displacement=list(SIGNS),
            per_outcome_computational_allowance=NUMERICAL_ALLOWANCE,
        ),
        panels=panels,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--acquire", type=Path)
    args = parser.parse_args()
    result = run()
    for panel in result["panels"]:
        summary(panel)
    if args.acquire:
        with args.acquire.open("x") as archive:
            json.dump(result, archive, allow_nan=False, separators=(",", ":"))
            archive.write("\n")
    else:
        canonical = json.loads(json.dumps(result, allow_nan=False))
        compare_records(json.loads((HERE / "results.json").read_text()), canonical)


if __name__ == "__main__":
    main()
