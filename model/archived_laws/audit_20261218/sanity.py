"""Independent controls on the 18 December snapshot. Run with -m from the repo root."""

from collections import Counter
import json
from pathlib import Path
import subprocess

import numpy as np

from model.candidate_laws.cadence import decoder

from . import cadence_control, hush_control

LAWS = Path(__file__).resolve().parents[1]
ROOT = LAWS.parents[1]


def scorecards():
    """Check references against tracked files, even in a populated research checkout."""
    tracked = set(subprocess.check_output(
        ["git", "ls-files", "-z"], cwd=ROOT
    ).decode().split("\0"))
    result = {}
    for name in ("cadence", "phase_ledger"):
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


def run():
    counts = scorecards()
    tape = cadence_control.audit()
    hush = hush_control.audit()
    if hush["max_input_error"] < .01:
        raise ValueError("Recheck Hush pooling on the new campaign")
    return dict(scorecards=counts, cadence=tape, cadence_no_clicks=cadence_no_clicks(),
                hush=hush)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
