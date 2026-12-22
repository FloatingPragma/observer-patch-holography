"""Signed spin along the exchanged link and a mirror current on the same injected stock."""

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def measure(rng, edges, native_turn, compare_lift, starts, interval):
    records = {}
    for sector in (0, 1):
        pooled = {}
        ideal = {}
        rows = []
        for edge in edges:
            v = law.port_vectors()[0]
            direction = v[edge[1]] - v[0]
            direction /= np.linalg.norm(direction)
            h_op = np.einsum("i,ijk->jk", direction, PAULI)
            _, eigenspin = np.linalg.eigh(h_op)
            R = native_turn(edge, sector)
            V = compare_lift(R)
            for arm in (
                "vector_exchange",
                "spin_independent_lift",
                "selected",
                "mirror",
            ):
                if arm not in pooled:
                    pooled[arm] = np.zeros((2, 3), dtype=int)
                    ideal[arm] = np.zeros((2, 3))
                # A source call and destination analyzer use the same oriented
                # port separation. Coherent transfer of this spin is supplied.
                controls = []
                for index in range(2):
                    if arm == "vector_exchange":
                        op = R
                    elif arm == "spin_independent_lift":
                        op = V
                    else:
                        enabled = index == (sector if arm == "selected" else 1 - sector)
                        op = V if enabled else np.eye(3)
                    projector = np.outer(
                        eigenspin[:, index], eigenspin[:, index].conj()
                    )
                    controls.append(np.kron(projector, op))
                transport = sum(controls)
                for index in range(2):
                    launched = np.kron(eigenspin[:, index], np.eye(3)[0])
                    received = (transport @ launched).reshape(2, 3)
                    probs = abs(eigenspin.conj().T @ received) ** 2
                    active = int(rng.binomial(starts, 0.5))
                    counts = rng.multinomial(
                        active, (probs / probs.sum()).ravel()
                    ).reshape(2, 3)
                    rows.append(
                        [int(edge[1]), arm, 2 * index - 1, active, counts.tolist()]
                    )
                    pooled[arm][index] += counts.sum(axis=0)
                    ideal[arm][index] += probs.sum(axis=0) / len(edges)
        read = {}
        for arm, table in pooled.items():
            rates = [interval(int(row[1]), int(row.sum())) for row in table]
            minus, plus = rates
            read[arm] = {
                "conversion_at_minus_and_plus": rates,
                "conversion_at_negative_minus_positive_helicity": [
                    minus[0] - plus[0],
                    minus[1] - plus[2],
                    minus[2] - plus[1],
                ],
            }
        records[str(sector)] = {
            "raw_columns": [
                "receiver_port",
                "arm",
                "source_helicity",
                "active",
                "terminal_spin_by_slot_counts",
            ],
            "raw": rows,
            "reads": read,
            "spin_blind_equal_mixture_selected_vs_mirror_max_difference": float(
                np.max(
                    abs(ideal["selected"].mean(axis=0) - ideal["mirror"].mean(axis=0))
                )
            ),
        }
    return records
