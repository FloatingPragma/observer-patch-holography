"""Reproduce the apparatus predictions and precision audit as JSON on stdout."""

import json
from dataclasses import asdict

from ..reciprocal_seam_v5.spheres import PINS
from . import conversion
from .cell import corner, weights
from .clock import compatible
from .experiment import run, seam
from .path import path_check
from .reader import infer, radius, resolve
from .sector import Law


def count_comparison():
    law = Law()
    traces = {block: conversion.trial(law, block, 0.20) for block in weights()}
    estimate = conversion.read(traces)
    faces = []
    for slot in (0, 1):
        owners = corner(1, slot)
        for block in weights():
            observed, signs = conversion.instrument(law, block, len(owners), 0.22, closed=True)
            expected = conversion.predict(estimate, block, len(owners), observed)
            variation = sum(abs(a - b) for a, b in zip(signs, expected, strict=True)) / 2
            faces.append({
                "owners": owners, "block": block, "receiver": owners[1],
                "spectator_occupation": observed, "probabilities": signs,
                "variation": variation,
            })
    return {
        "conversion": 1.0, "offset": 0.0, "traces": traces, "ideal": estimate,
        "precision_design_only": conversion.read(traces, radius(10**7, 8)),
        "faces": faces,
    }


def prediction():
    data = run()
    fit = {k: infer(v) for k, v in data["centre"].items()}
    u, k = resolve(fit["colour"].cost, fit["weak"].cost)
    long = {name: seam(Law(), name, 11.57, owner=1) for name in weights()}
    windows = {}
    for shots in (10**6, 10**7):
        error = radius(shots, 28)
        cal = {key: infer(v, error) for key, v in data["centre"].items()}
        windows[shots] = compatible(cal, long, 16, error)
    return {
        "source": "Paired Seam finite probabilities, no shots or archive observations",
        "wiring": {
            "release": PINS["release"], "seed": PINS["seed"],
            "level": 1, "digest": PINS["levels"]["1"]["archive"],
            "seam": corner(1, 0)[:2],
        },
        "port_cost_charge_multiplicity": weights(),
        "law": Law(),
        "calibration": fit,
        "imbalance_per_radian": u,
        "electric_per_radian": k,
        "long_stop": long,
        "precision_design_only": windows,
        "with_local_conversion": count_comparison(),
        "released_on_path": path_check(),
        **data,
    }


if __name__ == "__main__":
    print(json.dumps(prediction(), default=asdict, indent=2, allow_nan=False))
