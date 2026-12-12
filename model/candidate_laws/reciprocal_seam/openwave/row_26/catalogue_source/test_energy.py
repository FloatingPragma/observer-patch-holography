"""Independent circulation sum and material readout of each clock."""

from fractions import Fraction as Q
import json

import networkx as nx
import numpy as np
import pytest
from scipy.special import roots_hermitenorm

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source import (
    measure as m,
)


def receipt():
    return json.loads((m.HERE / "readings.json").read_bytes())


def test_sum_from_face_readings():
    data = m.source_data()
    graph = nx.Graph()
    taps = {}
    for pair, patch in zip(*data[:2], strict=True):
        graph.add_edge(*pair[:2], stiffness=pair[2])
        for i, face in enumerate(pair[:2]):
            t = sum(
                ((a == i) - (b == i)) * v
                for a, b, v in zip(
                    patch["left"], patch["right"], patch["e"], strict=True
                )
            )
            record = (t, Q(patch["corners"][i], 6))
            assert taps.setdefault(face, record) == record
    total = Q(0)
    for faces in nx.connected_components(graph):
        (lam,) = {d["stiffness"] for _, _, d in graph.subgraph(faces).edges(data=True)}
        entries = [taps[f] for f in faces]
        mean = sum(t for t, _ in entries) / sum(a for _, a in entries)
        total += sum(a * (t / a - mean) ** 2 for t, a in entries) / (2 * m.KAPPA * lam)
    summary, _ = m.inventory(data)
    assert receipt()["summary"] == summary
    assert total == Q(859, 168) == Q(summary["energy"])
    assert Q(summary["naive"]) - total == Q(5, 42)


def test_two_path_amplitudes_and_stationary_average():
    # Exact Gaussian characteristic function is not used here. Propagate
    # amplitudes at Gaussian quadrature nodes and sum intensities.
    nodes, weights = roots_hermitenorm(64)
    weights /= weights.sum()
    phi = np.arange(256) * 2 * np.pi / 256
    for z in receipt()["examples"]:
        lam, N = z["lam"], z["N"]
        assert len(z["bookings"]) == 28
        omega = np.sqrt(lam * (1 - lam / 36))
        sigma = np.sqrt(m.KAPPA * lam * N / (2 * omega))

        def read(y):
            theta = 3 * (y + sigma * nodes) / m.KAPPA
            # Initial upper stock splits. W applies opposite phases to
            # the two arms. Its final inverse leaves the same intensity.
            a = np.exp(1j * theta) / np.sqrt(2)
            b = -1j * np.exp(-1j * theta) / np.sqrt(2)
            arrival = np.abs(b + 1j * a) ** 2 / 2
            erased = (np.abs(a) ** 2 + np.abs(b) ** 2) / 2
            assert abs(weights @ erased - 0.5) < 1e-14
            return weights @ arrival

        for r in z["direct"]:
            y = float(Q(r["Y"]))
            assert abs(read(y) - r["lower_transfer"]) < 1e-11
            assert abs(read(-y) - read(y)) < 1e-13
        # Same fixed energy with arbitrary phase. The mean is invariant
        # under the step and distinguishes this mixture from the blank.
        for n in (0, 1, 19):
            ys = z["X"] * np.sin(phi + n * np.arccos(1 - lam / 18)) / omega
            avg = np.mean([read(y) for y in ys])
            assert abs(avg - z["random_phase_transfer"]) < 1e-11
            assert avg > read(0) + 0.001


def test_clock_inference_and_degenerate_controls():
    for z in receipt()["examples"]:
        assert m.infer(z["counts"][:3], z["N"]) == z["recovered"]
        for trial in (z["counts"][0], m.COPIES // 2):
            with pytest.raises(AssertionError):
                m.infer([trial] * 3, z["N"])
