"""An amplitude-free two-ring target and a frozen, independent lensing comparison."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json


def read():
    root = Path(__file__).resolve().parents[6] / "code/cosmology/rar_deep_regime"
    catalogue = root / "data/table2.dat"
    rings = []
    for line in catalogue.read_text().splitlines():
        fields = line.split()
        if fields[0] != "NGC3198":
            continue
        r, v, dv, gas, disk, bulge = map(Q, fields[2:8])
        if r not in (Q("20.05"), Q("40.10")):
            continue
        baryon = (
            gas * abs(gas) + Q("0.5") * disk * abs(disk) + Q("0.7") * bulge * abs(bulge)
        )
        # Units kpc (km/s)^2. Only the extra contribution is taken to be spherical.
        rings.append(
            (r, v, dv, [r * (speed**2 - baryon) for speed in (v - dv, v, v + dv)])
        )
    assert len(rings) == 2 and rings[1][0] == 2 * rings[0][0]
    inner, outer = (r[3] for r in rings)
    ratios = [outer[0] / inner[2], outer[1] / inner[1], outer[2] / inner[0]]
    assert 1 < ratios[0] < 2 < ratios[2]
    receipt = root / "receipts/lensing_profile.json"
    data = json.loads(receipt.read_bytes())
    fits = {}
    for name in ("KiDS-bright", "GAMA"):
        fit = data["profiles"][name]
        below = sum(
            b + a < v
            for b, a, v in zip(
                fit["projected_baryons"],
                fit["projected_anomaly"],
                fit["tangential_esd"],
                strict=True,
            )
        )
        fits[name] = dict(
            bins=fit["bins"],
            below_observed_bins=below,
            chisq=round(fit["chisq_profile"], 4),
        )
    return dict(
        galaxy="NGC3198",
        table_sha256=sha256(catalogue.read_bytes()).hexdigest(),
        radii_kpc=[float(r[0]) for r in rings],
        speeds_kms=[float(r[1]) for r in rings],
        speed_error_kms=[float(r[2]) for r in rings],
        G_times_enclosed_extra_mass_kpc_kms_squared=[float(r[3][1]) for r in rings],
        enclosed_mass_ratio=float(ratios[1]),
        speed_only_range=list(map(float, [ratios[0], ratios[2]])),
        lensing_receipt_sha256=sha256(receipt.read_bytes()).hexdigest(),
        frozen_rotation_scale_m_s2=data["fitted_sparc_a0_m_s2"],
        lensing=fits,
    )
