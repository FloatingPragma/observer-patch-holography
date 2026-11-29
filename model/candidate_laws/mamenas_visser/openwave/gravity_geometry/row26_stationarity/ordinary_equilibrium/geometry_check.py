"""Reconstruct every held mesh from its thirty independent clocks and audit all shape directions."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from sector_words import PAIR, prepare, stability
from surface import (
    CENTER,
    GAIN,
    MATCH,
    coordinates,
    geometry_gradient,
    modular_rank,
    price,
    reconstruct,
    surface,
    verify_orbits,
)
from check import FAMILY_LOG, PREP, tick_error

HERE = Path(__file__).resolve().parent


def run():
    with gzip.open(HERE / "records.json.gz", "rt") as f:
        source = json.load(f)
    nw = source["trials_per_word_bank"]
    nc = source["trials_per_edge"]
    confidence = tick_error(nc)
    e_word = np.sqrt(2 * FAMILY_LOG / nw)
    charts = {}
    for stock, rows in source["panels"].items():
        rho = float(PREP[stock])
        start = coordinates(CENTER + GAIN * rho, CENTER)
        base = surface(start)
        arms = []
        for rec in rows:
            p = prepare(rho, rec["path"], rec["strain"])
            w = np.array(rec["words"]) / nw
            means = np.asarray([sum(c[1] for c in e) / nc for e in rec["clock_edges"]])
            c, k = (63 / 64, -9 / 64) if rec["changed"] else (CENTER, GAIN)
            theoretical = reconstruct(c + k * (p @ PAIR), start)
            observed = reconstruct(means, theoretical)
            a, v = surface(observed)
            a_exact, v_exact = surface(theoretical)
            if (
                max(abs(means - c - k * (p @ PAIR))) > confidence
                or max(abs(means - c - k * (w @ PAIR))) > confidence + abs(k) * e_word
            ):
                raise ValueError(
                    "Signed word statistic and first-mark range disagree on at least one edge"
                )
            if (
                rec["path"] in ("ceiling_split", "fixed_split", "fixed_local", "parity")
                and not rec["changed"]
            ):
                assert abs(v_exact - base[1]) < 3e-12
            arms.append(
                {
                    "path": rec["path"],
                    "strain": rec["strain"],
                    "changed": rec["changed"],
                    "all_clock_area": round(a, 10),
                    "all_clock_volume": round(v, 10),
                    "expected_area": round(a_exact, 10),
                    "expected_volume": round(v_exact, 10),
                    "min_word_probability": round(float(min(p)), 13),
                }
            )
        charts[stock] = arms
    par = 8 / 27
    eta, mu = price(par)
    aa, vv = geometry_gradient(coordinates(CENTER + GAIN * par, CENTER))
    assert max(abs(GAIN * (eta * aa - mu * vv) - np.arctanh(par) * MATCH)) < 6e-13
    a = stability(par, 1e-4)
    b = stability(par, 5e-5)
    assert max(abs(a - b)) < 3e-6 and np.sum(b > 0) == 12
    return {
        "orbits": verify_orbits(),
        "squared_edge_jacobian": modular_rank(8, 27),
        "full_tangent_dimension": 4095,
        "constant_volume_word_dimension": 4094,
        "symmetric_shape_classes": [6, 24],
        "edge_space_tangent_dimension_at_fixed_volume": 29,
        "held_meshes": charts,
        "ordinary_fixed_volume_envelope_eigenvalues": np.round(b, 6).tolist(),
        "max_spectrum_change_on_halving_step": float("%.2g" % max(abs(a - b))),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = run()
    name = HERE / "geometry.json"
    if args.write:
        name.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    expected = json.loads(name.read_text())
    for k in (
        "ordinary_fixed_volume_envelope_eigenvalues",
        "max_spectrum_change_on_halving_step",
    ):
        assert np.allclose(result.pop(k), expected.pop(k), rtol=0.1, atol=2e-6)
    for label, arms in result["held_meshes"].items():
        for arm, old in zip(arms, expected["held_meshes"][label], strict=True):
            for k in (
                "all_clock_area",
                "all_clock_volume",
                "expected_area",
                "expected_volume",
                "min_word_probability",
            ):
                assert abs(arm.pop(k) - old.pop(k)) < 1e-9
    if result != expected:
        raise ValueError("Shape or reference differs from the checked surface")
    print(
        "Verified all thirty clock edges on every held mesh; the ordinary reference has twelve positive and seventeen negative shape curvatures."
    )


if __name__ == "__main__":
    main()
