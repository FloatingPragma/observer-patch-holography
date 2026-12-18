"""Calculate both clock records and recover the imposed parity control."""

from dataclasses import asdict
import json
from pathlib import Path

from ...reciprocal_seam_v5.spheres import PINS
from ...reciprocal_seam_v6.geometry import build_wilson_dirac, load_sphere
from .axes import observe, reconstruct
from .exchange import compare
from .reader import infer
from .source import band_check, launch, tally
from .stationarity import bounds


def supplied(level):
    receipt = Path(__file__).parents[2] / "reciprocal_seam_v6/research/mass/receipt.json"
    runs = json.loads(receipt.read_bytes())["test_3a_gap"][str(level)]["gap_scan"]
    row, = [v for v in runs if v["delta_over_muc"] == 0.005]
    return row["M_sphere"]


def calculate(level, step, error=1e-8):
    g = load_sphere(level)
    if not band_check(g, 4, step):
        raise ValueError("Unresolved frequency aliases")
    data = {}
    for control in (0, supplied(level), 2, 4):
        counts = tally(launch(g, control, step=step))
        data[str(control)] = {"counts": counts, "reading": infer(counts, error)}
    d = build_wilson_dirac(g)
    sea = {str(m): bounds(d, g["cell_area"], m) for m in (0, supplied(level))}
    return {"level": level, "sha256": PINS["levels"][str(level)]["archive"],
            "half_filled_release": {"load_bound": 1, "bounds": sea},
            "origin": 0, "source_step": step, "absolute_error": error, "interventions": data}


def tilted_comparison(error=1e-8):
    g = load_sphere(1)
    tilt, step = (0.4, -0.6, 0.1), 0.04
    if not band_check(g, 4, step):
        raise ValueError("Unresolved frequency aliases")
    trials = {}
    for control in (0, supplied(1)):
        records = observe(g, control, tilt=tilt, step=step)
        trials[str(control)] = {"counts": records, "third_axis": infer(records[2], error),
                                "six_axes": reconstruct(records, error)}
    return {"level": 1, "origin": 0, "source_step": step, "rotation_vector": tilt,
            "absolute_error": error, "interventions": trials}


def main():
    report = {
        "source": "Paired Seam with v6 Wilson transport, calculated probabilities",
        "wiring_release": PINS["release"], "seed": PINS["seed"],
        "cell": compare(),
        "tilted_comparison": tilted_comparison(),
        "spheres": [calculate(level, step) for level, step in ((1, 0.08), (2, 0.036), (3, 0.014))],
    }
    print(json.dumps(report, indent=2, allow_nan=False, default=asdict))


if __name__ == "__main__":
    main()
