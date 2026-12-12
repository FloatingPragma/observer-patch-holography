"""Replay the certified translation comparison on the complete neutral winding ladder."""

import argparse
import json
from pathlib import Path

from . import measure as M, certify, motion, probe


def reduce(value):
    if isinstance(value, dict):
        return {k: reduce(v) for k, v in value.items()}
    if isinstance(value, list):
        return [reduce(v) for v in value]
    if isinstance(value, float):
        return round(value, 8)
    return value


def run(archive=None):
    info = M.reader(archive)
    info["compressed"] = M.compression()
    data = M.build(46)
    orb = M.orbits(data, 46)
    lines = []
    certificates = []
    for m in range(6):
        trial = M.line(data, orb, m)
        centre = certify.proof(data, trial, m)
        certificates.append(centre)
        lines.append(trial)
        print("bin", m, centre, flush=True)
    assert all(c > certificates[0] + 40 for c in certificates[1:])
    assert certificates[1] > certificates[2] + 40
    readings = probe.meter(data, lines)
    for hit in readings["probes"]:
        e = hit.pop("energy")
        assert hit.pop("residual") < 1e-8
        gain = hit.pop("gain")
        hit["energy_nanounits"] = round(e * 1e9)
        hit["gain_nanounits"] = round(gain * 1e9)
    info["observations"] = readings
    info["terminal"] = motion.run(data, lines)
    return reduce(info)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--archive", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    result = run(args.archive)
    if args.write:
        assert args.archive
        with M.OUT.open("x") as f:
            f.write(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(M.OUT.read_bytes())
