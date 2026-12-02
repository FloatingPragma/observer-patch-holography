"""Exact matched-clock response on a declared common-turn epoch."""

from functools import cache
from itertools import combinations, product
import json

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from model.experiments.joined_seam.replay import LOADS, VACANT, charged_write
from model.executable_model.carrier import CELL_SEAMS, isomorphism


DIM = 5
PORTS = 12
ROOT = sp.sqrt(5)
FIELD = sp.QQ.algebraic_field(ROOT, sp.I)
IDENTITY = sp.eye(DIM)
PAULI = (sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1))
CENTRE = sp.diag(2, 2, 2, -3, -3)


@cache
def field_value(value):
    return FIELD.from_sympy(value)


def exact(matrix):
    return DomainMatrix([[field_value(sp.expand(value)) for value in row] for row in matrix.tolist()],
                        matrix.shape, FIELD)


def oriented_cell_frames():
    golden = (1 + ROOT) / 2
    vertices = []
    for a, b in product((1, -1), (golden, -golden)):
        vertices.extend(sp.Matrix(v) for v in ((0, a, b), (a, b, 0), (b, 0, a)))
    edges = [(a, b) for a, b in combinations(range(PORTS), 2)
             if sp.expand((vertices[a] - vertices[b]).dot(vertices[a] - vertices[b])) == 4]
    frame = sp.Matrix.hstack(*(vertices[p] for p in isomorphism(CELL_SEAMS, edges)))
    conjugate = frame.xreplace({ROOT: -ROOT})
    laplacian = 5 * sp.eye(PORTS)
    for a, b in CELL_SEAMS:
        laplacian[a, b] = laplacian[b, a] = -1
    for vectors, eigenvalue in ((frame, 5 - ROOT), (conjugate, 5 + ROOT)):
        assert exact(vectors * laplacian) == exact(eigenvalue * vectors)
        assert exact(vectors * vectors.T) == exact(sp.eye(3) * sum(vectors[:, 0].applyfunc(lambda x: x*x)) * 4)
    return frame, conjugate


def port_generators(frame, conjugate):
    """The explicitly supplied frame-to-turn rule, an intervention on the carried code."""
    out = []
    for port in range(PORTS):
        v, w = frame[:, port], conjugate[:, port]
        x, y, z = v
        cross = sp.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        colour = -sp.I * cross / 2 + v * v.T - (v.dot(v) / 3) * sp.eye(3)
        weak = -sum((component * matrix for component, matrix in zip(w, PAULI, strict=True)), sp.zeros(2)) / 4
        out.append(sp.diag(colour, weak) + CENTRE)
    return out


def probe_blades():
    """All traceless Hermitian coordinates, including between the two sectors."""
    for a in range(DIM - 1):
        yield f"{a}{a}-{a+1}{a+1}", IDENTITY[:, a] * IDENTITY[a, :] - IDENTITY[:, a+1] * IDENTITY[a+1, :]
    for a, b in combinations(range(DIM), 2):
        pair = IDENTITY[:, a] * IDENTITY[b, :]
        yield f"{a}{b}_re", pair + pair.T
        yield f"{a}{b}_im", sp.I * (pair - pair.T)


def slopes_for_generator(generator, blades):
    # P± = (I ± (|iB><I|+|I><iB|)/5)/2 on the stock and its dual.
    # Derivatives of the two complete outcomes about the idle control.
    weights = [sp.expand(sp.trace(blade * generator) / DIM) for _, blade in blades]
    return [[weight, -weight] for weight in weights]


def reconstruct(readout, blades, gram_inverse):
    coordinates = gram_inverse * sp.Matrix([DIM * pair[0] for pair in readout])
    return sum((value * blade for value, (_, blade) in zip(coordinates, blades, strict=True)), sp.zeros(DIM))


def readout_column(operator):
    """Positive-outcome slopes, in the order of probe_blades."""
    h = operator.to_list()
    values = [h[a][a] - h[a + 1][a + 1] for a in range(DIM - 1)]
    imaginary = field_value(sp.I)
    for a, b in combinations(range(DIM), 2):
        values.extend((h[a][b] + h[b][a], imaginary * (h[b][a] - h[a][b])))
    denominator = field_value(sp.Rational(1, DIM))
    return DomainMatrix([[v * denominator] for v in values], (len(values), 1), FIELD)


def current_records(generators):
    blades = list(probe_blades())
    assert all(exact(g) == exact(g.H) and sp.expand(sp.trace(g)) == 0 for g in generators)
    gram_inverse = sp.Matrix([[sp.trace(a * b) for _, b in blades] for _, a in blades]).inv()
    records = [slopes_for_generator(generator, blades) for generator in generators]
    recovered = [reconstruct(row, blades, gram_inverse) for row in records]
    assert all(exact(a) == exact(b) for a, b in zip(generators, recovered, strict=True))
    rows = sp.Matrix([[plus for plus, _ in readout] for readout in records])
    exact_rows = exact(rows.T)
    assert all(readout_column(exact(g)) == exact_rows.extract(range(len(blades)), [p]) for p, g in enumerate(generators))
    _, pivots = exact_rows.transpose().rref()
    assert len(pivots) == 12
    solver = exact_rows.extract(pivots, range(PORTS)).inv()
    traceless = [slopes_for_generator(g - CENTRE, blades) for g in generators]
    assert exact(sp.Matrix([[plus for plus, _ in readout] for readout in traceless])).rank() == 11
    mean = sum(recovered, sp.zeros(DIM)) / PORTS
    assert exact(mean) == exact(CENTRE)

    # Recover the ts coefficient for the two chronological orders of real
    # port events. Each difference is a Hermitian tangent i[A,B].
    coefficients = []
    for left, right in combinations(map(exact, recovered), 2):
        difference = (left * right - right * left).scalarmul(field_value(sp.I))
        target = readout_column(difference)
        coeff = solver * target.extract(pivots, [0])
        assert exact_rows * coeff == target
        coefficients.append(coeff)
    assert coefficients[0].hstack(*coefficients[1:]).rank() == 11
    return {
        "analyzer_labels": [label for label, _ in blades],
        "outcomes": ["plus", "minus"],
        "booked_probability_slopes": [[[str(a), str(b)] for a, b in row] for row in records],
        "reconstructed_current_rank": 12,
        "trace_removed_control_rank": 11,
        "ordered_compared_pairs": len(coefficients),
        "commutator_span_rank": 11,
        "isolating_centre_word_port_order": list(range(PORTS)),
    }


def spatial_clock(frame):
    length_squared = field_value(sp.expand(frame[:, 0].dot(frame[:, 0])))
    projection = (exact(frame.T) * exact(frame)).scalarmul(FIELD.one / (4 * length_squared)).to_Matrix()
    uniform = sp.ones(PORTS, 1) / sp.sqrt(PORTS)
    bright = 2 * projection[:, 0]
    assert sp.expand(bright.dot(bright)) == 1 and sp.expand(uniform.dot(bright)) == 0
    baseline = [sp.expand((u**2 + v**2) / 2) for u, v in zip(uniform, bright, strict=True)]
    swing = [sp.expand(u * v) for u, v in zip(uniform, bright, strict=True)]
    cohorts = []
    for tick in range(5):
        # The time unit is pi/(5-sqrt(5)), a quarter of the measured period.
        advance = (-sp.I) ** tick
        joint_counts = {}
        for tag, quadrature in (("cosine", sp.re(advance)), ("sine", -sp.im(advance))):
            weight = [a + quadrature * b for a, b in zip(baseline, swing, strict=True)]
            assert sp.expand(sum(weight)) == 1
            joint_counts[tag] = [str(value) for value in weight]
        cohorts.append(joint_counts)
    expected = [(1, 0), (0, 1), (-1, 0), (0, -1), (1, 0)]
    for cohort, (x, y) in zip(cohorts, expected, strict=True):
        for key, value in (("cosine", x), ("sine", y)):
            assert sp.simplify(sp.sympify(cohort[key][0]) - sp.Rational(1, 6) - value / (4 * sp.sqrt(3))) == 0
    return {"gap": str((5 - ROOT) / 2), "ports": list(range(PORTS)),
            "clock_quadratures_by_tick": expected, "complete_address_probabilities": cohorts}


def booked_turn(h, setting):
    scaled = sp.I * setting * h / 2
    return exact(IDENTITY + scaled) * exact(IDENTITY - scaled).inv()


def epoch_word(word, generators):
    """The isolated active epoch has no active coupling to an outside stock."""
    turn = exact(IDENTITY)
    tape = []
    for tick, event in enumerate(word, start=1):
        if isinstance(event, tuple):
            port, setting = event
            assert 0 <= port < PORTS
            turn = booked_turn(generators[port], setting) * turn
            record = [port, str(setting), "accepted"]
        else:
            record = [event, "idle" if event == "idle" else "refused"]
        tape.append({"tick": tick, "active_load": 1, "custody": "inside carrier", "request": record})
    return turn, tape


def finite_controls(generators):
    setting = sp.Rational(1, 16)
    positive, recorded = epoch_word(((0, setting), "park", "return"), generators)
    negative, reversed_phase = epoch_word(((0, -setting), "park", "return"), generators)
    idle, matching = epoch_word(("idle", "idle", "idle"), generators)
    assert positive * negative == exact(IDENTITY) and idle == exact(IDENTITY)
    assert [r["request"][-1] for r in recorded] == ["accepted", "refused", "refused"]
    blade = sp.diag(0, 0, 1, -1, 0)
    result = {}
    for name, unitary in (("positive", positive), ("negative", negative), ("idle", idle)):
        matrix = unitary.to_Matrix()
        v = sp.trace(matrix) / DIM
        w = -sp.I * sp.trace(blade * matrix) / DIM
        signed = sp.expand(2 * sp.re(sp.expand(sp.conjugate(v) * w)))
        result[name] = [sp.expand((1 + signed) / 2), sp.expand((1 - signed) / 2)]
    assert sp.expand(result["positive"][0] - result["negative"][1]) == 0
    assert result["positive"][0] > sp.Rational(1, 2) > result["negative"][0]
    assert result["idle"] == [sp.Rational(1, 2)] * 2
    return {"signed_phase_gain": str(setting), "tapes": [recorded, reversed_phase, matching],
            "held_two_outcome_phase_weights": {key: list(map(str, value)) for key, value in result.items()}}


def native_code_response():
    code_stocks = [stock for stock, load in enumerate(LOADS) if load == 1]
    for occupied_side in range(2):
        reference_pattern = None
        for stock in code_stocks:
            inputs = [VACANT, VACANT]
            inputs[occupied_side] = stock
            written = charged_write(*inputs)
            assert all({left, right} == {VACANT, stock} for _, _, left, right in written)
            pattern = {(coin, contrast, int(right == stock)): weight
                       for (coin, contrast, _, right), weight in written.items()}
            if reference_pattern is None:
                reference_pattern = pattern
            assert pattern == reference_pattern
    return {"one_load_write_columns_checked": 2 * len(code_stocks), "internal_response_rank": 0}


def gateway_clock_transfer():
    """Route the complete clock and payload through a single physical gateway."""
    paths = {0: (0,)}
    directed = CELL_SEAMS + tuple((b, a) for a, b in CELL_SEAMS)
    while len(paths) < PORTS:
        reached = paths.copy()
        for a, b in directed:
            if a in paths and b not in reached:
                reached[b] = (*paths[a], b)
        assert len(reached) > len(paths)
        paths = reached

    stock_at = list(range(2 * PORTS))
    dwells = []
    for p in range(PORTS):
        route = (*reversed(paths[p]), *(q + PORTS for q in paths[p]))
        forward = list(zip(route, route[1:]))
        for a, b in forward + forward[-2::-1]:
            stock_at[a], stock_at[b] = stock_at[b], stock_at[a]
            dwells.append([a, b])
    assert stock_at == list(range(PORTS, 2 * PORTS)) + list(range(PORTS))
    assert len(dwells) == 84
    elapsed_cycles_if_running = len(dwells) * (5 - ROOT) / 4
    assert elapsed_cycles_if_running.is_rational is False
    return {
        "gateway": [0, PORTS],
        "whole_stock_exchange_durations_in_pi_units": len(dwells),
        "isolated_seam_dwell_order": dwells,
        "source_addresses_at_receiver": stock_at[PORTS:],
        "relative_clock_phase_advance_during_route": "0",
        "all_open_clock_cycles_at_same_elapsed_exposure": str(elapsed_cycles_if_running),
    }


def run():
    frame, conjugate = oriented_cell_frames()
    generators = port_generators(frame, conjugate)
    return {
        "declared_matched_clock_response": current_records(generators),
        "joined_law_spatial_clock": spatial_clock(frame),
        "held_clock_and_custody_controls": finite_controls(generators),
        "unsupplemented_one_load_code_response": native_code_response(),
        "gateway_clock_custody": gateway_clock_transfer(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
