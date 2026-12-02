import json
from collections import deque
from types import SimpleNamespace

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26 import closed_surfaces
from model.candidate_laws.reciprocal_seam.openwave.row_26.closed_surfaces import (
    OBSERVATIONS, RECEIPT, copy_writers, run,
)


def test_all_relocations_and_witness():
    result = run()
    assert result == json.loads(RECEIPT.read_bytes())
    masks = result["by_source_counter_max_radius_certified_mask"]
    assert len(masks) == 80
    assert all(0 < mask < 2 ** (last + 1) and not mask & 1 for _, last, mask in masks)
    assert sum(mask.bit_count() for _, _, mask in masks) == 430
    assert sum(last for _, last, _ in masks) == 738
    witness = result["first_certified_surface"]
    with np.load(OBSERVATIONS, allow_pickle=False) as archive:
        arm = archive["rows"][1, witness["source"]]
        histories = archive["histories"][1, witness["source"]]
    boundary = witness["boundary"]
    assert np.array_equal(arm[0, boundary], arm[1, boundary])
    assert np.array_equal(np.where(histories[0] != histories[1])[1].reshape(80, 2),
                          np.tile(sorted([witness["source"], witness["counter"]]), (80, 1)))


def test_terminal_copy_depends_on_actual_emitter_setting():
    with np.load(OBSERVATIONS, allow_pickle=False) as archive:
        graph, reverse, rows = archive["neighbors"], archive["reverse"], archive["primary_rows"]
    source = int(np.flatnonzero(rows[:, 22] == 1)[0])
    receiver = int(graph[source, rows[source, 23]])
    writer = copy_writers(graph, reverse, rows)
    # A sampled coincidence of bits cannot prove equality in law when the
    # originating detector had a different setting.
    different_trial = rows.copy()
    different_trial[source, 29] = (int(rows[source, 29]) + 1) % 157
    assert np.array_equal(rows[receiver], different_trial[receiver])
    assert writer[receiver] != copy_writers(graph, reverse, different_trial)[receiver]
    forged = rows.copy()
    forged[receiver, 37 + reverse[source, rows[source, 23]]] ^= 1
    with pytest.raises(ValueError, match="copies disagree"):
        copy_writers(graph, reverse, forged)


def test_survey_against_independent_enrolled_distance_and_complete_bytes():
    with np.load(OBSERVATIONS, allow_pickle=False) as archive:
        graph, reverse, arms = archive["neighbors"], archive["reverse"], archive["rows"][1]
    masks = json.loads(RECEIPT.read_bytes())["by_source_counter_max_radius_certified_mask"]
    offers = arms[0, 0, :, 7]
    adjacent = [[] for _ in graph]
    for owner, peers in enumerate(graph):
        for slot, other in enumerate(peers):
            if offers[owner] & (1 << slot) and offers[other] & (1 << reverse[owner, slot]):
                adjacent[owner].append(int(other))
    for source, (counter, last, mask) in enumerate(masks):
        depth = {source: 0}
        pending = deque([source])
        while pending:
            owner = pending.popleft()
            for other in adjacent[owner]:
                if other not in depth:
                    depth[other] = depth[owner] + 1
                    pending.append(other)
        assert len(depth) == len(graph)
        assert last == max(depth.values()) - 2
        assert counter == min(i for i in depth if depth[i] == last + 2)
        low, high = arms[source]
        for k in range(1, last + 1):
            edges = [(i, j) for i in depth for j in adjacent[i] if depth[i] == k and depth[j] == k+1]
            boundary = sorted({v for pair in edges for v in pair})
            assert source not in boundary and counter not in boundary
            assert bool(mask & (1 << k)) == np.array_equal(low[boundary], high[boundary])


def test_archive_rejected_before_interpretation(monkeypatch):
    damaged = bytearray(OBSERVATIONS.read_bytes())
    damaged[len(damaged) // 2] ^= 1
    monkeypatch.setattr(closed_surfaces, "OBSERVATIONS", SimpleNamespace(read_bytes=lambda: damaged))
    with pytest.raises(ValueError, match="Observation archive differs"):
        run()
