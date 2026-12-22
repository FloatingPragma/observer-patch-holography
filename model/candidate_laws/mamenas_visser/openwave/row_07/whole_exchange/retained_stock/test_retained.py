"""Direct verification on complete six-level registers and intact observer references."""

import gzip
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange import exchange
from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange.retained_stock import (
    instrument as step,
)
from model.experiments.mamenas_visser_formation.reference import operators


def on_site(state, op, site):
    return np.moveaxis(np.tensordot(op, state, axes=(1, site)), 0, site)


def test_every_three_move_word_on_the_full_registers_and_two_uncut_references():
    start = np.zeros((6, 6, 6, 9), dtype=complex)
    for i, j in product(range(3), repeat=2):
        start[3 + i, 3 + j, 0, 3 * i + j] = 1 / 3
    for edges in (step.FORWARD, step.FORWARD[::-1]):
        for signs in product((1, -1), repeat=3):
            state = start.copy()
            marked = [True, True, False]
            for edge, sign in zip(edges, signs, strict=True):
                a, b = (step.FACE.index(p) for p in edge)
                state = (state + sign * np.swapaxes(state, a, b)) / 2
                marked[a], marked[b] = marked[b], marked[a]
                s = math.sqrt(2) if sign < 0 else 0.0
                Ks = operators(*edge, int(sign < 0))
                reference = block_diag(
                    *(exchange.reference_rotation(edge, k, s).T for k in (0, 1))
                )
                for j in (a, b):
                    # These sector-resolved Kraus operations annihilate the stayed branch.
                    state = on_site(state, reference @ Ks[int(marked[j])], j)
            expected = (math.prod(signs) / 8) * np.swapaxes(start, 0, 1)
            np.testing.assert_allclose(state, expected, rtol=0, atol=3e-15)


def test_terminal_entangled_parity_and_no_phase_in_orthogonal_first_records():
    for vector in step.first_record_kernel().values():
        # The direct and moving component share no nonzero entry of this record.
        assert vector[0] * vector[1].conjugate() == 0
    phi = np.array([1, 1j, 2]) / np.sqrt(6)
    ortho = np.array([1j, 1, 0]) / np.sqrt(2)
    assert abs(np.vdot(phi, ortho)) < 1e-14
    F6 = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    for source, expected in (
        (np.kron(phi, phi), 1),
        (np.kron(phi, ortho) - np.kron(ortho, phi), -1),
    ):
        embedded = np.zeros((6, 6), complex)
        embedded[3:, 3:] = source.reshape(3, 3) / np.linalg.norm(source)
        v = embedded.ravel()
        assert abs(np.vdot(v, F6 @ v).real - expected) < 1e-14
        assert abs(np.vdot(v, -F6 @ v).real + expected) < 1e-14


def test_complete_trials_and_flags():
    here = Path(__file__).parent
    result = json.loads((here / "results.json").read_bytes())
    raw = json.loads(gzip.decompress((here / "history_counts.json.gz").read_bytes()))
    for lab, banks in zip(result["labs"], raw, strict=True):
        for name, counts in banks.items():
            assert sum(counts.values()) == result["shots_per_setting"]
            check = lab["banks"][name]
            if "/fresh/" in name:
                assert check["three_moves"] == 0
            else:
                lo, hi = check["route_probability"]
                assert lo < 1 / 8 < hi
            for word in counts:
                if "/" not in word:
                    continue
                prep, *hops, last = word.split("/")
                assert prep in ("R", "+++11", "++-11")
                for received in hops:
                    assert len(received) == 5
                    assert all(s in "-+" for s in received[:3]) and received[-2:] in (
                        "01",
                        "10",
                    )
                assert last in ("pass", "miss", "stay") or last[-2:] == "11"
