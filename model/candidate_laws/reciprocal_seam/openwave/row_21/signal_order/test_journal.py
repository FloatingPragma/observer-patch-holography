"""Reconstruct the archived order independently and challenge the two signal readers."""

import gzip
import json
from itertools import product

from model.candidate_laws.reciprocal_seam.observer_tests.causality import causal_reading
from model.candidate_laws.reciprocal_seam.openwave.row_21.signal_order import chart, journal


def test_original_causal_reading_and_complete_intervention_receipts():
    assert (json.dumps(causal_reading.run(), indent=2) + "\n").encode() == causal_reading.RESULT.read_bytes()
    result = journal.report()
    assert journal.matches(journal.OUT, result)
    assert result["event_pairs_examined"] == 43*42//2
    assert result["fresh_pairs"] == 384 and result["productive_pairs"] == 381
    assert sum(count for rank, count in result["carried_rank_histogram"] if rank) == 363
    assert result["disputed_gateway"]["existing_address_offers"] == 4**6
    assert result["disputed_gateway"]["distinct_receiver_catalogues"] == 1
    assert result["disputed_gateway"]["fresh_load_first_slot_and_receiver_reading"] == [[x, 2, x] for x in range(3)]


def test_matrix_against_separately_deposited_sixteen_version_order():
    old_graph = json.loads(gzip.decompress((causal_reading.HERE/"observer-past-order.json.gz").read_bytes()))
    events = list(map(tuple, old_graph["events_owner_offset_and_version"]))
    past = [{i} for i in range(len(events))]
    for a, b in sorted(old_graph["covers_earlier_later_indices"], key=lambda edge: edge[1]):
        assert events[a][1]+1 == events[b][1]
        past[b].update(past[a])
    start = events.index((chart.CENTRE, 0))
    tip = events.index((chart.CENTRE, journal.STOP))
    window = {events[i] for i in past[tip] if start in past[i]}
    record = json.loads(journal.OUT.read_bytes())
    ordered = list(map(tuple, record["events_in_matrix_order"]))
    assert len(ordered) == len(window) and set(ordered) == window
    for i, row in enumerate(record["matrix"]):
        source = events.index(ordered[i])
        forecast = sum(1 << j for j, event in enumerate(ordered) if j != i and source in past[events.index(event)])
        assert int(row["productive_receiver_bits_hex"], 16) == forecast


def test_individual_ternary_origins_and_failure_of_lineage_transitivity():
    graph, loads, depth = journal.window()
    original, _ = journal.replay(graph, loads, depth)
    source, middle, receiver = (1597151119, 1), (1597151118, 2), (1597151115, 4)
    for origin in original[source]:
        responses = set()
        for value in (0, 1, 2):
            output, _ = journal.replay(graph, loads, depth, write=(source, {origin: value}))
            assert output[receiver] == original[receiver]
            responses.add(output[middle].get(origin))
        assert len(responses) == (3 if origin == 1597151117 else 1)

    labels = (1597150785, 1597151107)
    outcomes = set()
    for word in product(range(3), repeat=len(labels)):
        output, _ = journal.replay(graph, loads, depth, write=(middle, dict(zip(labels, word))))
        read = tuple(output[receiver][origin] for origin in labels)
        assert read == word
        outcomes.add(read)
    assert len(outcomes) == 9
