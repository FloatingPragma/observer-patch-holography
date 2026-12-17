"""Distinguish the terminal tag from a charge-free circulation mimicking both panels."""

import json
from fractions import Fraction as F
from itertools import combinations, pairwise

import numpy as np

from . import dial_field
from . import field_positions as fp
from .registration import HERE, digest


def verify(chart, panels, control):
    r = chart["cases"]["second"]
    g = r["guide"]
    neighbours = {a: row[:3] for a, *row in r["rows"]}
    ports = {a: row[3:] for a, *row in r["rows"]}
    cells = dial_field.rings(g, neighbours.__getitem__, chart["depth"])
    edges = sorted({e for _, _, c in cells for e in c})
    full = sorted({a for e in edges for a in e})

    def index(a, b):
        return edges.index(tuple(sorted((a, b)))), 1 if a < b else -1

    starts = [index(a, b) for a, b in pairwise(g)]
    taps = [
        index(a, neighbours[a][ports[a].index(p)])
        for h in fp.ROLES
        for a, p in panels[h]["taps"]
    ]
    # Check exact divergence for every merged face, away from the guide too.
    S = np.zeros((len(edges), len(cells)), int)
    B = np.zeros((len(full), len(edges)), int)
    for i, (a, b) in enumerate(edges):
        B[full.index(a), i] = 1
        B[full.index(b), i] = -1
    for j, (_, _, c) in enumerate(cells):
        for e, x in c.items():
            S[edges.index(e), j] = x
    assert not np.any(B @ S)
    G = B[[full.index(i) for i in g]]
    # All visible rows through step three draw only on faces inside this
    # replay window. Work backwards from the taps to compare both inputs.
    T = np.zeros((8, len(edges)), int)
    for i, (e, v) in enumerate(taps):
        T[i, e] = v
    J = np.zeros((len(edges), 4), int)
    for i, (e, v) in enumerate(starts):
        J[e, i] = v
    M = [T.astype(object)]
    support = []
    for step in range(3):
        A = M[-1]
        W = np.zeros((8, len(cells)), object)
        for i, j in zip(*np.nonzero(S), strict=True):
            if np.any(A[:, i]):
                W[:, j] += S[i, j] * A[:, i]
        use = np.flatnonzero(np.any(W, axis=0))
        support.append(max(cells[j][0] for j in use))
        assert support[-1] < chart["depth"]
        delta = np.zeros_like(A)
        for j in use:
            for e, v in cells[j][2].items():
                delta[:, edges.index(e)] += W[:, j] * F(v, int(9 * cells[j][1]))
        M.append(2 * A - M[max(step - 1, 0)] - delta)
    U = fp.LOAD - fp.LOAD[fp.PLACES.index("BC")]
    outcome = []
    for trial in control["solution"]:
        idx = trial["face_indices"]
        Z = S[:, idx] @ np.array(trial["coefficients"], int)
        assert not np.any(G @ Z)
        mask = []
        for m in M:
            # Retain only the nonzero detector support for the exact product.
            h = np.flatnonzero(np.any(m, axis=0))
            response = m[:, h] @ (J - Z)[h]
            diff = response @ U.T
            mask.append(int(np.count_nonzero(np.all(diff == 0, axis=0))))
            if trial["steps"] == 3:
                assert not np.any(response)
        outcome.append(
            {
                "candidate_faces": len(idx),
                "active_faces": sum(any(row) for row in trial["coefficients"]),
                "identical_by_write": mask,
            }
        )
    np.testing.assert_array_equal(
        (G @ J @ U.T).T, np.diff(U, axis=1, prepend=0, append=0)
    )
    return outcome, support


def readings():
    charge = np.diff(fp.LOAD, axis=1, prepend=0, append=0)
    blank = charge[fp.PLACES.index("BC")]
    groups = []
    for i in range(6):
        groups.append(
            max(
                len(np.unique(charge[:, take], axis=0)) if i else 1
                for take in combinations(range(5), i)
            )
        )
    assert groups[3] < 20 and groups[4] == 20
    fixed = []
    for k in range(3):
        for sel in combinations(range(5), k):
            if np.sum((charge[:, sel] == blank[list(sel)]).all(1)) == 1:
                fixed.append("".join("ABCDE"[i] for i in sel))
    assert fixed == ["BC"]
    tests = []
    for row, (i, j), word in zip(charge, fp.PAIRS, fp.PLACES, strict=True):
        options = [int((charge[:, a] == row[a]).sum()) for a in range(5)]
        assert min(options) == 4
        yes = (charge[:, i] == 0) & (charge[:, j] == -3)
        assert yes.sum() == 1 and row[i] == 0 and row[j] == -3
        tests.append(
            {
                "claim": word,
                "matched_port_sums": row.tolist(),
                "rejects_blank": bool(any(row != blank)),
                "single_min_candidates": min(options),
                "two_matches": int(yes.sum()),
            }
        )
    y = charge[:, -1] - blank[-1]
    assert [int(np.sum(y == v)) for v in (-4, -1, 0)] == [4, 4, 12]
    return {
        "max_distinct_fixed": groups,
        "smallest_fixed_reject_blank": fixed,
        "all": tests,
    }


def make():
    files = [
        HERE / (p + ".json")
        for p in ("strand_chart", "strand_signs", "field_control", "field_cross")
    ]
    chart, signs, ctrl, event = [json.loads(p.read_bytes()) for p in files]
    assert signs["chart"] == ctrl["source"] == digest(files[0])
    assert chart["manifest_sha256"] == event["source"]["manifest_sha256"]
    control, support = verify(chart, signs["panels"], ctrl)
    return {
        "source": event["source"],
        "guide": event["guide"],
        "inputs": {f.name: digest(f) for f in files},
        "scope": "2a to 2b. Allow any integer face circulation in the prepared sharp experiment. The same charge is readable in the signed port sum after the free field stage. The extra local readings are finite predictions.",
        "controls": control,
        "support": support,
        "checks": readings(),
        "CABE_predicted_E_change": {
            t: {
                "difference": -1 if t == "4" else -4,
                "predicted_rate_interval": v["direct_interval"],
            }
            for t, v in event["tags"].items()
        },
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
