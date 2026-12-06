"""Check the released causal placements and their transverse clock ambiguity."""

import json
from hashlib import sha256

from sympy import Matrix, Rational, Function, diff, simplify, symbols

from ....cosmology import causal_four_step_audit as audit


def acquire(archive):
    result = audit.calculate(archive)
    raw = (audit.HERE / "causal-four-step-audit.json").read_bytes()
    assert json.loads(json.dumps(result)) == json.loads(raw)
    geometry = json.loads((audit.SCOPE / "order-geometry.json").read_bytes())
    depth = geometry["nonplanar_order_witness"]["chosen_z_chart_units"]
    assert depth > 1
    # g=Omega^2 eta. Compute the normal timelike
    # curvature in the t,z plane from the connection; the other axes decouple.
    t, z, k = symbols("t z k", real=True)
    coords = (t, z)
    profile = Function("Omega")(z)
    w = z * (1 - z * (z - 1) / (depth * (depth - 1)))
    omega = 1 + k * w**2 / (1 + w**2)
    metric = Matrix.diag(-(profile**2), profile**2)
    inverse = metric.inv()

    def gamma(a, b, c):
        return simplify(
            sum(
                inverse[a, j]
                * (
                    diff(metric[j, b], coords[c])
                    + diff(metric[j, c], coords[b])
                    - diff(metric[b, c], coords[j])
                )
                / 2
                for j in range(2)
            )
        )

    curvature = diff(gamma(1, 0, 0), z) - diff(gamma(1, 1, 0), t)
    curvature += sum(
        gamma(1, 1, j) * gamma(j, 0, 0) - gamma(1, 0, j) * gamma(j, 1, 0)
        for j in range(2)
    )
    assert simplify(curvature.subs(profile, omega).doit().subs(z, 0)) == 2 * k and all(
        omega.subs(z, h) == 1 and diff(omega, z).subs(z, h) == 0 for h in (0, depth)
    )
    rows = []
    for slope in [-Rational(1, 16), 0, Rational(1, 16)]:
        # A static mirror at z=1 has measured radar range 1 on the plane clock.
        rate = 1 / omega.subs({k: slope, z: 1})
        rows.append(
            dict(
                k=str(slope),
                normal_tidal_curvature=str(2 * slope),
                radar_range=1,
                received_over_emitted_frequency=str(rate),
            )
        )
    return dict(
        order_receipt_sha256=sha256(raw).hexdigest(),
        centre=result["centre_offset"],
        events=result["measurements"]["event_count"],
        agreed_order_pairs=result["measurements"]["closed_total_pairs"],
        timelike_pairs=result["measurements"]["closed_comparable_pairs"],
        depths_occupied_in_nonplanar_chart=[0, depth],
        transverse_control=rows,
    )
