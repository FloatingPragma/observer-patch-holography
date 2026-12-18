"""Independent controls on the 18 December snapshot. Run with -m from the repo root."""

from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path
import subprocess

import numpy as np

from model.candidate_laws.cadence import decoder
from model.candidate_laws.reciprocal_seam_v5 import dynamics

from . import cadence_control, hush_control

LAWS = Path(__file__).resolve().parents[1]
ROOT = LAWS.parents[1]


def scorecards():
    """Check references against tracked files, even in a populated research checkout."""
    tracked = set(subprocess.check_output(
        ["git", "ls-files", "-z"], cwd=ROOT
    ).decode().split("\0"))
    result = {}
    for name in ("cadence", "phase_ledger", "reciprocal_seam_v5"):
        folder = LAWS / name
        groups = json.loads((folder / "assessment.json").read_bytes())["groups"]
        generated = json.loads((folder / "EVALUATION.json").read_bytes())
        if groups != generated["requirements"]:
            raise ValueError(f"{name} has a stale evaluation")
        rows = [r for g in groups for r in g["criteria"]]
        ids = [r["id"] for r in rows]
        if len(ids) != len(set(ids)) or len(ids) != 53:
            raise ValueError(f"Recheck the criteria in {name}")
        for row in rows:
            if row["status"] != "open" and not row.get("evidence"):
                raise ValueError((name, row["id"], "missing evidence"))
            for target in row.get("evidence", []):
                if target.split("#")[0] not in tracked:
                    raise ValueError((name, row["id"], target))
        result[name] = {
            group: dict(Counter(r["status"] for r in rows
                                if r["id"].startswith("OW-") == ow))
            for group, ow in (("foundation", False), ("openwave_local", True))
        }
    return result


def cadence_no_clicks():
    """Withhold even the terminal meter readings. Read only incidence from disk."""
    with np.load(cadence_control.TAPE, allow_pickle=False) as z:
        ops = decoder.build_dual_operators_from_topo(dict(
            ei=z["ei"], ej=z["ej"], n_cells=int(z["n_cells"]),
            corner_loops=np.split(z["corner_loops_flat"], z["corner_loops_ptr"][1:-1]),
        ))
    result = decoder.decode_proposition_cut_six_from_dops(
        {"X_f": ops["X_f"], "A_face": ops["A_face"]}
    )
    # The arbitrary orientation of a degenerate eigenspace can vary by LAPACK.
    np.testing.assert_allclose(result["de_sitter_curvature_K_star"], 1., atol=.01)
    return result


def seam():
    """Test local fairness, then vary shared-link priority on every labelled triple."""
    odd = 0
    for a, b in product(range(7), repeat=2):
        total = dynamics.LOADS[a] + dynamics.LOADS[b]
        odd += total % 2
        for field in range(-6, 7):
            weights = np.zeros(3)
            for t in dynamics.write(a, b, field):
                x, y = dynamics.LOADS[t.left], dynamics.LOADS[t.right]
                if x + y != total or abs(x - y) > 1:
                    raise ValueError((a, b, field, t))
                weights[x] += abs(t.amplitude)**2
            expected = np.zeros(3)
            for u in (total // 2, (total + 1) // 2):
                expected[u] += .5
            np.testing.assert_allclose(weights, expected, atol=1e-14, rtol=0)

    def distribution(labels, edges):
        state = dynamics.primary(labels, edges, (0, 0))
        loads = defaultdict(float)
        for (word, _), prob in dynamics.distribution(state).items():
            loads[tuple(dynamics.LOADS[a] for a in word)] += prob
        return {k: round(v, 12) for k, v in loads.items()}

    edges = [(0, 1), (1, 2)]
    changed = sum(distribution(t, edges) != distribution(t, edges[::-1])
                  for t in product(range(7), repeat=3))
    leftover = distribution((0, 4, 6), edges)[(0, 2, 1)]
    np.testing.assert_array_equal([odd, changed, leftover], [20, 216, .25])
    return dict(odd_inputs=odd, changed_on_reversing_priority=changed,
                probability_of_021=leftover)


def run():
    counts = scorecards()
    tape = cadence_control.audit()
    hush = hush_control.audit()
    if hush["max_input_error"] < .01:
        raise ValueError("Recheck Hush pooling on the new campaign")
    return dict(scorecards=counts, cadence=tape, cadence_no_clicks=cadence_no_clicks(),
                hush=hush, seam=seam())


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
