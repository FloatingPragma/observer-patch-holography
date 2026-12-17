"""Preselect a cube in each of two independent triples using only P's calibration."""

import json

import numpy as np

from .packet_map import NAMES, PLAN
from .registration import digest

SCALE = 6000
DEN = 10**6


def make():
    card = json.loads(PLAN.read_bytes())
    home = card["homes"]["P"]
    x = np.array(home["positions"])
    maps = home["certificate"]
    y = np.asarray(maps["terminal"]) @ x
    z = np.column_stack([x, y - x])
    a = z - z.mean(axis=0)
    l = np.linalg.pinv(a.T)
    # Quantize the right inverse and impose the zero sum exactly.
    scale = 10**9
    k = np.rint(l * scale).astype(int)
    k[0] = -k[1:].sum(axis=0)
    right = k / scale
    defect = np.abs(a.T @ right - np.eye(6)).sum(axis=1).max()
    cost = np.max(abs(right).sum(axis=1))
    shift = SCALE / DEN
    margin = 1 / 9 - cost * shift
    assert margin > 0.001 and defect < 1e-7
    q = maps["calibration_error"][-1]
    return {
        "manifest_sha256": card["manifest_sha256"],
        "map": digest(PLAN),
        "steps": SCALE,
        "den": DEN,
        "radius": shift,
        "labels": NAMES,
        "targets": 3**6,
        "scale": scale,
        "allocation": k.tolist(),
        "center": z.mean(axis=0).tolist(),
        "peak": cost,
        "headroom": margin,
        "residual": defect,
        "distance_error": float(q + defect * shift + 1e-10),
        "detectors": {h: p["certificate"]["late"] for h, p in card["homes"].items()},
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
