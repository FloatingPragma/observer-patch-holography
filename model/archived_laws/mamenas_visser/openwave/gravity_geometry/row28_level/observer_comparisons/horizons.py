"""Test identifying the OPH screen area with horizons at the observing epoch."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
CHAINS = HERE.parent / "bao-cmb-columns.txt.gz"


def measure():
    raw = gzip.decompress(CHAINS.read_bytes())
    _, weight, h0, omega = np.loadtxt(raw.splitlines()[1:], unpack=True)
    assert (weight > 0).all() and ((0 < omega) & (omega < 1)).all()
    grid = json.loads((HERE.parent / "results.json").read_text())["grid"]["grid"]
    vac = float(next(x for x in grid if x["L"] == 202)["H_Lambda_km_s_Mpc"])
    mu = (1 - omega) / omega
    # Matter includes the late pressureless component; future radiation is
    # omitted in the numerical approximation. Any positive radiation makes
    # H(a) >= H_Lambda as well, preserving the inequality for the horizon.
    x, q = leggauss(48)
    x, q = (1 + x) / 2, q / 2
    event = (1 / np.sqrt(1 + mu[:, None] * x**3)) @ q
    present = np.sqrt(omega)
    required = h0 * np.sqrt(omega) / vac
    assert np.all(present < event) and np.all(event < 1)
    for j in (int(np.argmin(mu)), int(np.argmax(mu)), len(mu) // 2):
        direct = quad(lambda a: 1 / (a * a * np.sqrt(1 + mu[j] / a**3)), 1, np.inf)[0]
        assert abs(direct - event[j]) < 1e-12

    def summary(values):
        order = np.argsort(values)
        w = np.cumsum(weight[order])
        levels = values[
            order[np.searchsorted(w, np.array([0.025, 0.5, 0.975]) * w[-1])]
        ]
        return {
            "mean": float(np.average(values, weights=weight)),
            "quantiles_025_50_975": levels.tolist(),
        }

    return dict(
        dimensionless_radius_rel_to_asymptotic_de_Sitter_on_each_chain_row={
            "level202_screen": summary(required),
            "present_apparent": summary(present),
            "present_future_event": summary(event),
        },
        level202_area_rel_to_asymptotic_area=summary(required**2),
        mean_weighted_fraction_with_required_radius_exceeding_each={
            "asymptotic": float(np.average(required > 1, weights=weight)),
            "present_apparent": float(np.average(required > present, weights=weight)),
            "present_event": float(np.average(required > event, weights=weight)),
        },
        present_screen_radius_Mpc=299792.458 / vac,
        columns_sha256=hashlib.sha256(raw).hexdigest(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    data = json.loads(
        json.dumps(measure()), parse_float=lambda x: float(f"{float(x):.10g}")
    )
    path = HERE / "horizons.json"
    if options.write:
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    elif data != json.loads(path.read_text()):
        raise ValueError("Horizon comparison changed")
    print("Verified the screen, apparent and event-horizon radius comparison.")
