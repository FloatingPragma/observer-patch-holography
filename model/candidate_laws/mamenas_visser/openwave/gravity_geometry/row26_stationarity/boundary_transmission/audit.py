"""Independent joint-record and clock versus service audit."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

base = Path(__file__).resolve().parent
r = json.loads((base / "transmissions.json").read_bytes())
beams = json.loads((base / "weighted-pulses.json").read_bytes())
bits = np.array(list(product((0, 1), repeat=3)))
sign = 1 - 2 * bits
active = np.clip(sign[:, 0] + sign[:, 1] - 2 * sign[:, 2], 0, 2) == 2
assert active.tolist() == [False, True, False, True, False, True, False, False]
with np.load(base / "complete-joints.npz") as arrays:
    for bath, fs in r["baths"].items():
        for family, panels in fs.items():
            for t, region in panels["arms"].items():
                key = bath + "_" + family + "_" + t.replace("/", "d")
                joint = arrays[key + "_one_service_raw"]
                assert joint.size == 512 and joint.sum() == r["shots_per_panel"]
                assert (
                    sha256(joint.tobytes()).hexdigest()
                    == region["complete_joint_raw_checksum"]
                )
                full = arrays[key + "_all_activations"]
                assert full.size == 4096 and full.sum() == r["shots_per_panel"]
                assert (
                    sha256(full.tobytes()).hexdigest()
                    == region["complete_joint_activation_checksum"]
                )
                for position, g in enumerate(region["gateways"]):
                    marginal = joint.reshape((8,) * 3).sum(
                        axis=tuple(j for j in range(3) if j != position)
                    )
                    assert marginal[active].sum() == g["heard_activation"]
                    c = arrays[key + "_outside_" + str(g["port"])]
                    assert c.shape == (16, 6, 6) and c.sum() == r["shots_per_panel"]
                    assert abs(np.dot(g["raw"], active) - g["activation"]) < 4e-16
                    if family == "opposite_admixtures" and bath == "ordinary":
                        other = panels["arms"][str(-Q(t))]["gateways"][position]
                        np.testing.assert_allclose(
                            g["raw"], other["raw"], atol=2e-15, rtol=0
                        )
                        np.testing.assert_allclose(
                            g["conditional_outside_clicks"],
                            other["conditional_outside_clicks"],
                            atol=2e-15,
                            rtol=0,
                        )
assert (
    abs(
        r["baths"]["ordinary"]["same_admixture"]["native_transmission_derivative"]
        + float(Q(161 * 107, 384**2))
    )
    < 2e-9
)
assert (
    abs(
        r["baths"]["six_uniform"]["same_admixture"]["native_transmission_derivative"]
        + float(Q(25, 144))
    )
    < 2e-9
)
panel = beams["experiments"]["ordinary_modular"]
z = beams["normalization_z"]
assert (
    abs(
        panel["reference_only_area_per_pulse"]
        * panel["reference_only_price_nats_per_area"]
        - 2 * z
    )
    < 1e-13
)
for name, member in panel["arms"].items():
    for value in member["arms"].values():
        for g in value["gateways"]:
            counts = np.array(g["recipe_by_idle_active_quiet_active_deflected"])
            assert (
                counts.sum() == beams["per_gateway_trials"]
                and counts[:, 1:].sum() == g["pulses"]
            )
    ci = member["simultaneous_99_corrected"]
    expected = member["reference_modular_score_secant"] if name.startswith("0") else 0
    assert ci[0] < expected < ci[1]
print(
    "Verified complete raw and activation joints, terminal marginals, exact signed slopes and independent ordinary pricing."
)
