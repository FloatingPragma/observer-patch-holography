"""Simultaneous error bands using the whole stopped trajectory as one experiment."""

import json
from math import exp, log, sqrt

import numpy as np

from . import join as j
from . import relay as r

LEVEL = 28.0


def stopped(row, seen, probes, gates):
    # Correct the fixed gate and reference size first. Site i has the
    # coefficient given below per admitted sign minus half a trial.
    bank = r.relay(j.N)
    q = bank["q"][: j.B - 1, : j.B - 1]
    G = np.linalg.inv(np.eye(len(q)) - q)
    N = np.cos(np.arange(1, j.B) * np.pi / (2 * j.N))
    a = row[:-1] * N * bank["loss"] / (4 * j.D * j.S * r.K * bank["bulk"][: j.B - 1])
    u = G @ (a / 2)
    # Every repeated visit along a path has the same colour.
    mu = q @ u
    var = q @ (u * u) - mu**2
    assert min(var) > -1e-20
    start = np.array(j.START) - 1
    initial = 2 * j.S * (1 - 4 * j.D**2) * sum(u[start] ** 2)
    nominal = initial + 2 * j.S * sum(G[start] @ var)
    variance = initial + seen @ var
    # Use a deterministic increment bound and a tilt chosen from the
    # model, never from the measured deviation or the realized variance.
    c = max(2 * max(abs(u[start])), max(abs(mu)) + max(abs(u)))
    t = 1 / (sqrt(nominal / (2 * LEVEL)) + c / 3)
    walk = LEVEL / t + t * variance / (2 * (1 - t * c / 3))
    gate = sqrt((probes @ ((a / gates) ** 2)) * LEVEL / 2)
    return {"paths": float(walk), "gates": gate, "total": float(walk) + gate}


def run():
    record = json.loads((r.HERE / "join.json").read_text())
    p = record["traces"]
    grid = record["field"]["r"]
    seen = np.array([x["paths"] for x in p.values()], float)[:, :, :, :3].sum(
        axis=(0, 1, 3)
    )
    offers = np.array(
        [[row["answers"] for row in block["probes"]] for block in p.values()]
    ).sum(axis=(0, 2))
    gates = np.array(record["gates"])
    assert np.all(seen + 2 * np.array(record["reference_tickets"]) == offers)
    e = np.eye(j.B)
    tests = []
    for cut in record["cuts"]:
        R = cut["R"]
        matrix = np.array([j.integrate(grid, h, R) for h in e]).T
        bounds = [stopped(row, seen, offers, gates) for row in matrix]
        x = cut["nominal_calibration"]
        theory = cut["expected_finite"]
        finite = abs(cut["predicted_entropy"] - theory)
        eps = bounds[1]["total"] * log(2)
        assert finite <= eps
        cross = cut["journal"] - cut["predicted_entropy"]
        correction = cut["applied_weights"] - theory
        common = eps + cut["journal_width"]
        assert abs(cross - correction) < common
        tests.append(
            {
                "R": R,
                "slope": x,
                "bounds": bounds,
                "entropy_from_area": cut["predicted_entropy"],
                "entropy_width": eps,
                "journal_minus_area": cross,
                "calibration_difference": correction,
                "comparison_width": common,
            }
        )
    distances = []
    for pair in record["intervals"]:
        lo, hi = pair["stations"]
        row = np.array(
            [j.integrate(grid, h, hi)[0] - j.integrate(grid, h, lo)[0] for h in e]
        )
        distances.append(
            {
                "between": [lo, hi],
                "contrast": pair["corrected"],
                **stopped(row, seen, offers, gates),
            }
        )
    return {
        "manifest": record["manifest"],
        "exception": 4 * (len(tests) * 3 + len(distances)) * exp(-LEVEL),
        "visits": int(seen.sum()),
        "offer_count": int(offers.sum()),
        "bounds": tests,
        "distances": distances,
    }


if __name__ == "__main__":
    (r.HERE / "precision.json").write_text(json.dumps(run(), indent=2) + "\n")
