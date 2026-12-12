"""On six occupied launch addresses compare work, inertia and the inward release."""

import argparse
import json
from math import exp, pi, sqrt, sin, cos, hypot, fsum
from pathlib import Path
import numpy as np

from ...row_26.operational_coarea.consensus_code.instrument import require

HERE = Path(__file__).resolve().parent
CONE = HERE.parents[1] / "row_26/vacuum_release/cone/measurements.json"
STATES = {
    "cold": (1, 0, 0, 0),
    "same": (3 / 4, 0, 0, 1 / 4),
    "reverse": (0, 1, 0, 0),
    "zero": (1 / 4, 2 / 3, 0, 1 / 12),
}


# rho_{ij} is real. The ±k pair receives equal weight inside each group.
def density(weights):
    rho = np.array(
        [
            [
                fsum(p * cos(k * (i - j) * pi / 3) for k, p in enumerate(weights)) / 6
                for j in range(6)
            ]
            for i in range(6)
        ]
    )
    require(
        np.linalg.eigvalsh(rho).min() > -1e-14 and abs(np.trace(rho) - 1) < 1e-14,
        "Invalid ensemble",
    )
    return rho


def measures(row, q, weights):
    rho = density(weights)
    x, y = row["center"]
    r = hypot(x, y)
    grad = [
        (x * cos(t * pi / 3 + pi / 6) + y * sin(t * pi / 3 + pi / 6)) / (sqrt(3) * r)
        for t in range(6)
    ]
    nearest = [exp(-q * q * k / 72) for k in row["costs_one"]]
    second = [exp(-q * q * k / 72) for k in row["costs_two"]]
    hops = [rho[i - 1, i] * nearest[i] for i in range(6)]
    # -sum_i hops_i cos(phi_i-phi_{i-1}) gives the entire variable kinetic energy.
    mobility = fsum(hops[i] * (grad[i] - grad[i - 1]) ** 2 for i in range(6))
    # Both orders of each two-hop pair. The diagonal averages cancel
    # including the third, outward branch at every initial owner.
    a = fsum(
        rho[i - 1, (i + 1) % 6]
        * (grad[i - 1] + grad[(i + 1) % 6] - 2 * grad[i])
        * second[i]
        / 2
        for i in range(6)
    )
    return dict(inward=a, mobility=mobility, work_amplitude=fsum(hops)), hops


def run():
    receipt = json.loads(CONE.read_text())
    checks = 0
    output = []
    for sphere in receipt["spheres"]:
        require(
            sphere["manifest_sha256"]
            == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a",
            "Release",
        )
        for row in sphere["readings"]:
            for q in (0, 1, -3):
                values = {}
                profiles = {}
                for label, weights in STATES.items():
                    values[label], profiles[label] = measures(row, q, weights)
                raw = row["tags"][str(q)]
                for k in ("mobility", "inward"):
                    np.testing.assert_allclose(
                        values["cold"][k], raw[k], atol=1e-9, rtol=0
                    )
                np.testing.assert_allclose(
                    profiles["same"], profiles["reverse"], atol=1e-15, rtol=0
                )
                np.testing.assert_allclose(
                    profiles["same"], profiles["zero"], atol=1e-15, rtol=0
                )
                base = values["cold"]["inward"]
                for key, ratio in [("same", 1), ("reverse", -0.5), ("zero", 0)]:
                    np.testing.assert_allclose(
                        values[key]["inward"], ratio * base, atol=1e-15, rtol=0
                    )
                if q:
                    require(
                        values["reverse"]["inward"] < 0 < values["same"]["inward"],
                        "Parity",
                    )
                checks += 1
                if sphere["level"] == 4 and row["face"] == 4:
                    output.append(
                        dict(
                            packet=row["packet"],
                            q=q,
                            readings={
                                arm: {
                                    k: float(f"{v:.8g}") if abs(v) > 1e-14 else 0
                                    for k, v in item.items()
                                }
                                for arm, item in values.items()
                            },
                        )
                    )
    return dict(banks=checks, display=output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    path = HERE / "ring.json"
    result = run()
    if parser.parse_args().verify:
        require(result == json.loads(path.read_text()), "Changed controls")
    else:
        path.write_text(json.dumps(result, indent=2) + "\n")
    print(result["banks"], result["display"][-1])
