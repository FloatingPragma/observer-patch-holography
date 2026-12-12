"""Test the matched source on three independent instruments before identifying units."""

import json
from pathlib import Path
from math import pi, log
import argparse
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region import (
    disks,
)

HERE = Path(__file__).resolve().parent
COLD = HERE.parent
OW = COLD.parents[3]
LIGHT = OW / "row_27/phase_source/stationary/medium/dynamic"


def fetch(folder, file="readings"):
    return json.loads((folder / (file + ".json")).read_text())


def join():
    drive = fetch(COLD / "source/stress")
    history = fetch(COLD / "source/history")
    matched = history["slopes"]["high_minus_same_address"]
    index = fetch(LIGHT)
    low = drive["balanced"]["low_weight"]
    D = float(np.dot([-low, low - 1, 1], drive["inferred"]))
    np.testing.assert_allclose(
        [
            matched["D"],
            *np.multiply(index["source"]["bonds"], 2),
            index["source"]["work"],
            drive["profiles"]["common"]["equal_addresses"],
            drive["profiles"]["active"]["equal_addresses"],
        ],
        D,
        rtol=5e-9,
    )
    p = drive["profiles"]
    contact = (8 * p["8"]["equal_addresses"] - 4 * p["4"]["equal_addresses"]) / 48
    np.testing.assert_allclose(contact, pi * D, rtol=1e-9)
    h = -0.25 * log(0.25) - 0.75 * log(0.75)
    clock = 2 * h / (3 * pi)
    windows = matched["windows"]
    slopes = {}
    series = np.zeros(56)
    for k, v in windows.items():
        series[int(k)] = v["conditional"]
    joint = fetch(HERE, "disks")
    for a, b in ((42, 48), (48, 55)):
        read = float(disks.projection(a, b, series))
        np.testing.assert_allclose(read, 4 * h / 3 * D, rtol=1e-12)
        slopes[f"{a}-{b}"] = dict(
            history=read,
            per_rate_flux={
                s: (
                    D * disks.projection(a, b, np.asarray(t["slopes"]).mean(axis=1))
                ).tolist()
                for s, t in joint.items()
            },
        )
    survey = fetch(COLD / "dual", "survey")
    H = survey["fine"][0]["H"] * D
    u, v = H * (1 - 8 / (3 * pi)), H * 4 / (3 * pi)
    np.testing.assert_allclose(u / 2, matched["shell"], rtol=1e-10)
    X = index["coefficient"]
    assert 0 < u < v and X > 0
    ratios = np.array(
        [k["shift"] for record in index["records"] for k in record["tests"]]
    ).reshape(-1, 2)
    assert np.all(ratios[:, 0] > ratios[:, 1]) and np.all(ratios > 0)
    return dict(
        work=D,
        profile_projection=contact,
        slopes=slopes,
        history=dict(
            required_interval=clock,
            rail_interval=pi,
            ratio=clock / pi,
            required_wave_speed=pi / (4 * h / 3),
            required_drive=disks.C * 4 * h / (3 * pi),
            residual_if_paired_matched={str(r): D * h / (3 * r) for r in (42, 48, 55)},
        ),
        cone=dict(
            radial=u,
            tangential=v,
            shell=u / 2,
            required_index_difference=(u - v) / 2,
            measured_per_renewal=2 * X,
            radial_to_tangent_min=float(np.min(ratios[:, 0] / ratios[:, 1])),
            pairs=len(ratios),
            optical_only_static_mass_per_renewal=1.5 * X,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = join()
    if parser.parse_args().verify:
        disks.check(result, fetch(HERE, "paired"))
        print(
            "Verified common preparation, entropy projections and optical anisotropy."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
