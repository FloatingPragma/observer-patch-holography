"""Read two source directions. No input here is a measured proper area or clock."""

from pathlib import Path
from math import log
from hashlib import sha256
import argparse
import json

HERE = Path(__file__).resolve().parent


def read():
    src = HERE.parent / "virial/total/gradients.json"
    data = json.loads(src.read_bytes())
    rows = {}
    beta = log(1.5)
    for key in ("same_weak_light", "same_work"):
        obs = data["contrasts"][key]
        w, z = (obs[name] for name in ("time_weights", "log_overlap_weights"))
        assert len(w) == len(z) == 5
        assert max(w) == min(w) and max(z) == min(z)
        assert abs(sum(w) - obs["work"]) < 5e-11
        x, y = obs["work"], sum(z)
        rows[key] = dict(work=x, overlap_derivative=y, entropy_slope=beta*x)
    a, b = rows.values()
    assert a["overlap_derivative"] == b["work"] == 0
    # Error allocations of the two-return inversion, added across five
    # contacts. Round the totals upward to include export roundoff.
    dx, dy = 5.01e-6, 4.26e-5
    lower = (abs(a["work"])-dx)*(abs(b["overlap_derivative"])-dy)-dx*dy
    assert lower > 0.00055
    return dict(
        run=data["run"], gradients_sha256=sha256(src.read_bytes()).hexdigest(),
        readings=rows, per_row_absolute_budget=[dx, dy],
        determinant_magnitude_lower_bound=round(lower, 12)-1e-12,
        physical_bulk_calibration=None, proper_boundary_calibration=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    if parser.parse_args().verify:
        assert read() == json.loads((HERE / "readings.json").read_text())
        print("Both directions resolved. No proper geometry assumed.")
    else:
        print(json.dumps(read(), indent=2))
