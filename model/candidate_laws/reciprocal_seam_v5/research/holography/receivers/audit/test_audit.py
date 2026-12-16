"""Compare the implementation to explicit descriptions after independent renamings."""

import json
import os
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam_v5.research.holography.receivers import (
    identity,
    reciprocal,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.receivers.audit import (
    walks,
)

HERE = Path(__file__).resolve().parent


def read(file):
    return json.loads((HERE / file).read_bytes())


def test_edge_counts():
    out = read("mount.json")
    g = np.array(out["overlap_attended"])
    assert np.array_equal(g, g.T)
    assert g.sum() == 2 * (169238451 + 32610454)
    assert g.sum() + out["overlap_declined"] + out["off_panel"] == 3 * out["origins"]
    assert (
        out["all_core"]
        and not out["off_board"]
        and sum(out["off_panel_attended"]) == 39506
    )


def test_sensitive_witness():
    exact = read("walks.json")
    assert [x["first"] for x in exact["early"]] == [1, 2, 3, 4, 5]
    assert exact["without_reverse"]["first"] is None
    assert exact["early"][-1]["example"] == {
        "path": [2, 1, 2, 0, 0],
        "diff": {"currents": [[-1, 0, 0], [0, 0, 0]]},
    }
    counts = read("shell.json")
    assert counts["trace"][-1] == [9343, 9343, 1]


def test_permutation_and_indistinguishable_twins():
    # Two isomorphic trees carrying matched histories and identical reports.
    # A third copy differs only by one endpoint current.
    n = 36
    edges = np.full((n, 3), n, dtype=np.uint32)
    flux = np.full((n, 3), -128, dtype=np.int8)
    data = np.zeros(n, dtype=identity.ROW)
    for j in range(3):
        start = 12 * j
        for x in range(11):
            u = start + x
            s = 2 if x % 2 else 1
            edges[u, s] = u + 1
            edges[u + 1, 0] = u
            flux[u, s] = 1 if j == 2 and x == 6 else 0
            flux[u + 1, 0] = -flux[u, s]

    def implementation(rng):
        # Reindex homes and journal rows independently. All identifying keys are arbitrary.
        ptr = rng.permutation(n).astype(np.int32)
        row = rng.permutation(n).astype(np.int32)
        board = np.empty_like(edges)
        board[ptr] = np.r_[ptr, n][edges]
        tape = np.empty_like(flux)
        tape[ptr] = flux
        index = np.empty(n, dtype=np.int32)
        index[ptr] = row
        home = np.empty(n, dtype=np.int32)
        home[row] = ptr
        clone = data.copy()
        clone["k"] = rng.integers(0, 2**32, n, dtype=np.uint32)
        facts = identity.public(clone, tape[home])
        reverse = reciprocal.slots(home, index, board, tape)
        back = reverse @ np.array([1, 4, 16])
        classes, todo, _, _ = identity.divide(facts)
        code = (classes[todo].astype(np.uint64) << 6) + back[todo].astype(np.uint64)
        order = code.argsort()
        todo, _, _ = identity.assign(
            classes, todo[order], code[order][:-1] == code[order][1:], n
        )
        history = []
        for _ in range(8):
            history.append(np.equal.outer(classes[row], classes[row]))
            children = identity.feed(index, board, tape, home[todo])
            todo, _, _ = identity.refine(classes, todo, children)
        return np.array(history)

    oracle = []
    for i in range(n):
        back = tuple(3 if j == n else edges[j].tolist().index(i) for j in edges[i])
        oracle.append((tuple(flux[i]), back))
    expected = []
    for _ in range(8):
        unique = {value: i for i, value in enumerate(set(oracle))}
        codes = [unique[value] for value in oracle] + [-1]
        expected.append(np.equal.outer(codes[:n], codes[:n]))
        oracle = [(codes[i], *(codes[j] for j in edges[i])) for i in range(n)]
    rng = np.random.default_rng(1236)
    for _ in range(12):
        answer = implementation(rng)
        assert np.array_equal(answer, expected)
        assert answer[:, 0, 12].all() and answer[5, 0, 24] and not answer[6, 0, 24]


@pytest.mark.skipif(
    "OPH_STAGED_202" not in os.environ, reason="requires authenticated local stage"
)
def test_direct_walks():
    root = Path(os.environ["OPH_STAGED_202"])
    for tag, shell in [("walks.json", False), ("shell.json", True)]:
        out = walks.audit(root / "v5-matched.bin", root / "contacts", shell)
        assert json.dumps(out, indent=2) + "\n" == (HERE / tag).read_text()
