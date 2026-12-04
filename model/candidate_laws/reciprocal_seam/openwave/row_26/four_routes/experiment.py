"""Run the four observer comparisons on two authenticated cuts of the electric release."""

import argparse
from hashlib import sha256
from math import isclose
import json
from pathlib import Path
from .dust_light import compare as dust_comparison
from .guards import mediated_force
from .optics import intensity_read
from .survey import range_panel, link_kernel, transverse_control
from ..causal_stationarity.shared_birth_diamond import mounted_rows, enrolled_graph
from ..signed_loop import DEFAULT, require

HERE = Path(__file__).resolve().parent
ROWS = HERE.parent.parent


def measure(archive):
    paths = [
        ROWS / "row_19/two-collar-source.json",
        HERE.parent / "causal_stationarity/aperture.json",
        HERE.parent / "causal_stationarity/shared-birth-diamond.json",
    ]
    data, aperture, birth = [json.loads(p.read_bytes()) for p in paths]
    rows = {r: mounted_rows(archive, r) for r in (3000, 7904)}
    surveys = range_panel(data, aperture, enrolled_graph(rows[3000]))
    kernel = [link_kernel(rows[r], birth) for r in rows]
    require(kernel[0] == kernel[1], "Causal link result changes across truncations")
    return {
        "release": data["release"],
        "mount_manifests": birth["manifest_sha256"],
        "input_sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        "six_baselines": surveys,
        "transverse_beacons": transverse_control(rows[3000], birth),
        "causal_link_propagation": kernel[0],
        "native_guard_interaction": mediated_force(
            rows[3000], data["ownerOffsetsInOrder"][:6]
        ),
        "local_optical_interference": intensity_read(archive),
        "ten_frame_dust_off_axis_control": dust_comparison(),
    }


def check_dust(actual, saved):
    if type(actual) is not type(saved):
        return False
    if isinstance(actual, dict):
        return actual.keys() == saved.keys() and all(
            check_dust(v, saved[k]) for k, v in actual.items()
        )
    if isinstance(actual, list):
        return len(actual) == len(saved) and all(
            check_dust(a, b) for a, b in zip(actual, saved, strict=True)
        )
    if isinstance(actual, float):
        return isclose(actual, saved, rel_tol=1e-12, abs_tol=1e-8)
    return actual == saved


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=DEFAULT)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    out = json.dumps(measure(args.archive), default=str, indent=2) + "\n"
    if args.verify:
        actual = json.loads(out)
        saved = json.loads((HERE / "receipt.json").read_text())
        comparison = "ten_frame_dust_off_axis_control"
        require(
            check_dust(actual.pop(comparison), saved.pop(comparison)),
            "Dust readout differs",
        )
        require(
            json.dumps(actual, sort_keys=True, allow_nan=False)
            == json.dumps(saved, sort_keys=True, allow_nan=False),
            "Native four-route receipt differs",
        )
        print("Verified all four routes on the mounted Level 202 release.")
    else:
        print(out, end="")
