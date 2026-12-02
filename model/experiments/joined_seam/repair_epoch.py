"""Exact records for the coherent guarded repair epoch on a two-seam wedge."""

import argparse
from itertools import product
import json
from pathlib import Path

import sympy as sp

from model.executable_model.carrier import CELL_SEAMS
from .replay import DOUBLE, KAPPA, LOADS, PORT_CHARGES, VACANT, charged_write


PORTS = (0, 1, 10)
EDGES = ((0, 1), (0, 10))
BASIS = tuple(
    word for word in product(range(len(LOADS)), repeat=len(PORTS))
    if sum(LOADS[x] for x in word) == 2 and sum(PORT_CHARGES[x] for x in word) == -6
)
OCCUPATIONS = tuple(sorted({tuple(LOADS[x] for x in word) for word in BASIS}, reverse=True))
IDENTITY = sp.eye(len(BASIS))


def strict_write(edge):
    """Return the written stock and private collar coordinates of the accepted branch."""
    i, j = map(PORTS.index, edge)
    columns = []
    for word in BASIS:
        column = {}
        for (coin, contrast, left, right), amplitude in charged_write(word[i], word[j]).items():
            if abs(contrast) == 2:
                output = list(word)
                output[i], output[j] = left, right
                output = tuple(output)
                assert output in BASIS
                column[(output, coin, contrast)] = amplitude
        columns.append(column)
    rows = tuple(sorted({row for column in columns for row in column}))
    operator = sp.SparseMatrix(len(rows), len(BASIS), {
        (row, j): column[coordinates]
        for j, column in enumerate(columns) for row, coordinates in enumerate(rows)
        if coordinates in column
    })
    ready = sp.diag(*(int(abs(LOADS[word[i]] - LOADS[word[j]]) == 2) for word in BASIS))
    assert operator.H * operator == ready
    return rows, operator, ready


def guarded_epoch(arrivals, writes):
    """Receive both request flags before serving the fixed address order."""
    assert tuple(sorted(arrivals)) == EDGES
    pending = IDENTITY
    accepted = {}
    for edge in EDGES:
        rows, write, ready = writes[edge]
        accepted[edge] = write * pending
        pending = (IDENTITY - ready) * pending
        i, j = map(PORTS.index, EDGES[1 - EDGES.index(edge)])
        assert all(abs(LOADS[word[i]] - LOADS[word[j]]) <= 1 for word, _, _ in rows)
    accepted[None] = pending
    assert sum((op.H * op for op in accepted.values()), sp.zeros(len(BASIS))) == IDENTITY
    return accepted


def endpoint_swap(edge):
    i, j = map(PORTS.index, edge)
    permutation = IDENTITY.copy()
    for column, word in enumerate(BASIS):
        swapped = list(word)
        swapped[i], swapped[j] = swapped[j], swapped[i]
        permutation[column, column] = 0
        permutation[BASIS.index(tuple(swapped)), column] = 1
    assert permutation.H * permutation == IDENTITY
    return permutation


def occupation_weights(amplitudes, words):
    weights = dict.fromkeys(OCCUPATIONS, sp.S.Zero)
    assert len(amplitudes) == len(words)
    for amplitude, word in zip(amplitudes, words, strict=True):
        weights[tuple(LOADS[x] for x in word)] += amplitude * sp.conjugate(amplitude)
    return [sp.simplify(weight) for weight in weights.values()]


def phase_readout(source, arrivals, writes, half_contact, control):
    accepted = guarded_epoch(arrivals, writes)
    low_ready = writes[EDGES[1]][2]
    early_reads = (("ready", low_ready), ("quiet", IDENTITY - low_ready)) if control == "early_ready_copy" else ((None, IDENTITY),)
    records = []
    for early_record, early_projector in early_reads:
        for edge, branch in accepted.items():
            launched = branch * early_projector * source
            if edge is None:
                recovered = ((None, launched),)
            else:
                rows, write, _ = writes[edge]
                if control == "signed_contrast_copy":
                    recovered = tuple((d, write.H * sp.diag(*(int(row[2] == d) for row in rows)) * launched) for d in (-2, 2))
                else:
                    recovered = ((None, write.H * launched),)
                assert sum(((state.H * state)[0] for _, state in recovered), sp.S.Zero).simplify() == sp.simplify((launched.H * launched)[0])
            for contrast_record, state in recovered:
                weights = occupation_weights(half_contact * state, BASIS)
                records.append((early_record, edge, contrast_record, weights))
    assert sum(sum(weights) for _, _, _, weights in records) == 1
    return records


def flight_readout(arrivals, writes, timing):
    accepted = guarded_epoch(arrivals, writes)
    source = IDENTITY[:, BASIS.index((DOUBLE, VACANT, VACANT))]
    flight = endpoint_swap(EDGES[1])
    if timing == "before":
        source = flight * source
    records = []
    for edge, branch in accepted.items():
        output = branch * source
        words = [row[0] for row in writes[edge][0]] if edge is not None else BASIS
        if timing == "after":
            # The moving edge stays blank in every nonzero guarded branch of this arm.
            if edge == EDGES[1]:
                assert output == sp.zeros(output.rows, 1)
            words = [(word[2], word[1], word[0]) for word in words]
        records.append((None, edge, None, occupation_weights(output, words)))
    assert sum(sum(weights) for _, _, _, weights in records) == 1
    return records


def encode_records(records):
    return [dict(early_read=early, committed_edge=edge,
                 serviced=[(address, "commit" if address == edge else "quiet") for address in EDGES],
                 signed_contrast=contrast, weights=[str(p) for p in weights])
            for early, edge, contrast, weights in records]


def run():
    assert len(BASIS) == 15 and len(OCCUPATIONS) == 6 and all(edge in CELL_SEAMS for edge in EDGES)
    writes = {edge: strict_write(edge) for edge in EDGES}
    plus = IDENTITY[:, BASIS.index((DOUBLE, VACANT, VACANT))]
    minus = IDENTITY[:, BASIS.index((VACANT, DOUBLE, VACANT))]
    swap = endpoint_swap(EDGES[0])
    assert all(KAPPA * (LOADS[left] - LOADS[right])**2 % 4 == 0 for left, right, _ in BASIS)
    half = ((1 - sp.I) * (IDENTITY + sp.I * swap)) / 2
    comparisons = []
    flights = []
    for arrivals in (EDGES, EDGES[::-1]):
        for sign in (1, -1):
            source = half * (plus if sign == 1 else minus)
            expected_source = (plus + sign * sp.I * minus) / sp.sqrt(2)
            assert sp.simplify(abs((expected_source.H * source)[0])**2) == 1
            for control in ("guard", "early_ready_copy", "signed_contrast_copy"):
                records = phase_readout(source, arrivals, writes, half, control)
                nonzero = [weights for _, _, _, weights in records if sum(weights) != 0]
                expected = dict.fromkeys(OCCUPATIONS, sp.S.Zero)
                if control == "guard":
                    expected[(0, 2, 0) if sign == 1 else (2, 0, 0)] = sp.S.One
                    assert nonzero == [list(expected.values())]
                else:
                    expected[(0, 2, 0)] = expected[(2, 0, 0)] = sp.Rational(1, 4)
                    assert nonzero == [list(expected.values())] * 2
                assert all(edge == EDGES[0] for _, edge, _, weights in records if sum(weights) != 0)
                comparisons.append(dict(arrival_order=arrivals, source_phase=sign, control=control, records=encode_records(records)))
        for timing, edge, occupation in (("before", EDGES[1], (1, 0, 1)), ("after", EDGES[0], (0, 1, 1))):
            records = flight_readout(arrivals, writes, timing)
            expected = dict.fromkeys(OCCUPATIONS, sp.S.Zero)
            expected[occupation] = sp.S.One
            assert [(winner, weights) for _, winner, _, weights in records if sum(weights) != 0] == [(edge, list(expected.values()))]
            flights.append(dict(arrival_order=arrivals, lower_pi_contact=timing, records=encode_records(records)))
    return dict(ports=PORTS, columns=len(BASIS), terminal_occupations=OCCUPATIONS,
                phase_comparisons=comparisons, flight_comparisons=flights)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare the replay with the stored exact records")
    args = parser.parse_args()
    records = json.dumps(run(), indent=2) + "\n"
    if args.check:
        path = Path(__file__).with_name("repair_epoch_records.json")
        assert path.read_text() == records, "exact repair epoch records changed"
    else:
        print(records, end="")
