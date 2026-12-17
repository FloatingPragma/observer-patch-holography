"""Check the ordinary journals against unmonitored releases and the coherent inverse."""

import json
from math import exp

import numpy as np

from .port_prediction import M
from .registration import HERE, digest


def compare_phase(x, y):
    a = np.vdot(x, y)
    return np.linalg.norm(y - a / abs(a) * x, 2)


def make():
    paths = [
        HERE / (x + ".json")
        for x in (
            "journal_return",
            "journal_checks",
            "patch_transfer",
            "compass_forecast",
        )
    ]
    u, v, p, s = [json.loads(x.read_bytes()) for x in paths]
    assert digest(paths[0]) == v["prediction_sha256"]
    assert len({r["manifest_sha256"] for r in (u, v, p, s)}) == 1
    assert u["sweeps"] == v["sweeps"] and v["order"] == M and v["attempts"] == 2**52
    a = np.array(u["free_real"]) + 1j * np.array(u["free_imag"])
    b = np.array(p["return_real"]) + 1j * np.array(p["return_imag"])
    errors = []
    x, y = [np.array(s["surveys"][t]["positions"]) for t in "PT"]
    transform = s["T_to_P"]
    rot = np.array(transform["matrix"])
    shift = np.array(transform["translation"])
    centre = 0
    check = 0
    for key, data in u["predictions"].items():
        direct = np.array(v["answers"][key]) / 2**52
        assert np.all(np.sum(direct, axis=1) == 1)
        d = np.array(data)
        errors.extend(abs(d - direct).ravel())
        centre = max(
            centre, np.linalg.norm(d @ x - (d @ y @ rot + shift), axis=1).max()
        )
        check = max(check, np.linalg.norm((d - direct) @ x, axis=1).max())
    return {
        "manifest_sha256": u["manifest_sha256"],
        "sources": {f.name: digest(f) for f in paths},
        "readings": len(errors),
        "worst": max(errors),
        "unitarity": np.linalg.norm(a @ a.conj().T - np.eye(9), 2),
        "coherent_difference": compare_phase(a, b),
        "mean_registration": centre,
        "mean_check": check,
        "failure": 2 * 924 * exp(-(2**53) * (8e-8 - 1e-12) ** 2),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
