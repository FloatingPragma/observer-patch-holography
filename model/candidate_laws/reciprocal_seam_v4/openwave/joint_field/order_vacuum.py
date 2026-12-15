"""Move the magnetic shear across the clock cut on the Level 1 proposal."""

import json
from pathlib import Path

import numpy as np

from . import first, vacuum

OUT = Path(__file__).with_suffix(".json")


def report():
    record = first.check_chart(False)
    chart, support, c, areas, k, _, lift, _, _ = vacuum.modes()
    s, t = support[0], support[2]
    lam = vacuum.H**2 * k
    variance = lift[s] ** 2
    net = float(variance.sum())
    # For each mode with shear r the c5 cross moment is +r/2 in units
    # of either variance. Applying the shear without changing c5 adds 2r².
    r = np.sqrt(lam)
    unit = np.ones_like(r)
    shear = np.stack((unit, r), axis=-1)

    def after(sign):
        cov = np.array([[unit, sign * r / 2], [sign * r / 2, unit]]).transpose(2, 0, 1)
        return float(variance @ np.einsum("ni,nij,nj->n", shear, cov, shear))

    shifted, matched = after(1), after(-1)

    # A transverse preparation with zero central flux: tilt proportional
    # to the incident row of the curl, so the electric kick on s is +1.
    tilt = c[s] / (vacuum.H * np.sum(c[s] ** 2 / areas))
    kick = vacuum.H * c @ (tilt / areas)
    assert abs(kick[s] - 1) < 1e-12 and abs(tilt.sum()) < 1e-12
    gains = first.bank(chart)
    base = first.compare(0, net, "sharp")
    rows = []
    for direction in (0, 1, -1):
        field_before = -direction * kick
        same = first.compare(direction, shifted, "sharp")
        rows.append(
            dict(
                kick=direction,
                forward=float(base[0]),
                reverse_matched=float(
                    first.compare(
                        field_before[s] + direction * kick[s], matched, "sharp"
                    )[0]
                ),
                reverse_covariance_only=float(
                    first.compare(direction, matched, "sharp")[0]
                ),
                reverse_unchanged=float(same[0]),
            )
        )
    return dict(
        scope="Supplied electric/exchange and magnetic factors, one Level 1 contact.",
        manifest=record["manifest_sha256"],
        source=first.LINK,
        receiver=first.HOME,
        modes=len(k),
        unit_flux_tilt={int(i): float(tilt[i]) for i in np.flatnonzero(tilt)},
        electric_variance=net,
        unmatched_variance=shifted,
        sharp_at_11=rows,
        remote_minus_parked=dict(
            forward=float(-gains[t, s] * first.J * base[1]),
            reverse_raw=0,
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
