"""Coast the six complete Level 3 field launches after holding both stocks."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

from . import sphere_field as sf

LAST = 50


def rotation(out, t):
    if t <= sf.STEPS:
        return out["transform"][t]
    x, p = np.split(out["transform"][-1], 2)
    angle = (t - sf.STEPS) * 2 * np.arcsin(sf.H * np.sqrt(out["eigenvalues"]) / 2)
    co, si = np.cos(angle)[:, None], np.sin(angle)[:, None]
    nu = out["omega"][:, None]
    return np.vstack((co * x + (si / nu) * p, co * p - si * nu * x))


def export(out):
    s = np.sqrt(out["area"])[:, None]
    q = out["axes"] / s
    p = out["axes"] * s
    nu = out["omega"]
    vac = block_diag((q / (2 * nu)) @ q.T, (p * (nu / 2)) @ p.T)
    arm = np.array([*sf.ARMS, "sharp_held"])
    assert np.array_equal(out["arms"], arm[:-1])
    factors = []
    means = []
    covariances = []
    energies = []
    for t in range(LAST + 1):
        k = min(t, sf.STEPS)
        x, pi = np.split(rotation(out, t), 2)
        f = np.vstack((q @ x, p @ pi))
        m = np.pad(out["mean"][k], ((0, 1), (0, 0)))
        d = np.pad(out["cov_change"][k], ((0, 1), (0, 0), (0, 0)))
        full = d + m[:, :, None] * m[:, None, :]
        h = (pi.T @ pi + (nu[:, None] * x).T @ (nu[:, None] * x)) / 2
        factors.append(f)
        means.append(m @ f.T)
        covariances.append(d)
        energies.append(np.einsum("ij,aji->a", h, full))
    np.testing.assert_allclose(
        energies[sf.STEPS :],
        np.tile(energies[sf.STEPS], (LAST - sf.STEPS + 1, 1)),
        rtol=0,
        atol=1e-12,
    )
    return dict(
        mu=np.stack(means),
        vac=vac,
        F=np.stack(factors),
        delta=np.stack(covariances),
        arms=arm,
        area=out["area"],
        seams=out["seams"],
        C=out["curl"],
        H_eff=np.stack(energies),
    )


def receipt(out, z):
    # Oriented electric 84–87 on the raw transverse field. The static
    # part is removed by transverse projection before taking the square.
    n = len(out["area"])
    row = z["C"][out["active_index"]]
    assert np.flatnonzero(row).tolist() == [40, 41] and row[40] == 1
    vector = np.r_[row, np.zeros(n)]
    var = vector @ z["vac"] @ vector
    x = z["mu"] @ vector
    c = vector @ z["F"]
    extra = x**2 + np.einsum("ti,taij,tj->ta", c, z["delta"], c)
    theta = 2 * np.arcsin(sf.H * np.sqrt(out["eigenvalues"]) / 2)
    assert theta[0] > 0 and np.min(np.diff(theta)) > 7.4e-5 and theta[-1] < np.pi
    modal = sf.field_energy(out)[-1]
    background = modal @ ((out["active_sample"] / out["omega"]) ** 2)
    return dict(
        source=sf.sphere_input.read(),
        phase_average=np.r_[background, 0.0].tolist(),
        minimum_angle_gap=float(np.min(np.diff(theta))),
        cutoff=out["cutoff"],
        hold_after=sf.STEPS,
        arms=z["arms"].tolist(),
        counts=list(range(LAST + 1)),
        unit=1e-10,
        vacuum_variance=float(var),
        field_price_at_hold=z["H_eff"][sf.STEPS].tolist(),
        mean=np.rint(x * 1e10).astype(int).tolist(),
        second_excess=np.rint(extra * 1e10).astype(int).tolist(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path)
    parser.add_argument("--mounted", action="store_true")
    args = parser.parse_args()
    out = sf.export(args.mounted)
    records = export(out)
    if args.export:
        with args.export.open("xb") as dest:
            np.savez_compressed(dest, **records)
    print(json.dumps(receipt(out, records), indent=2, allow_nan=False))
