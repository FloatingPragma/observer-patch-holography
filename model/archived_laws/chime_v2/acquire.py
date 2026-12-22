"""Obtain fresh thermal field trials and the joint audit record on the same loads."""

import json
from pathlib import Path
import numpy as np
from ..chime import conditioning, sphere
from . import meters, audit_record

ROOT = Path(__file__).parent / "records"


def acquire(level, root=ROOT):
    log = sphere.settle(level, 1801 + level)
    matches = json.loads(
        (ROOT.parents[1] / "chime" / "records" / str(level) / "home.json").read_text()
    )
    if matches != log:
        raise ValueError("load preparation drifted")
    tape, clk = meters.acquire(log, 200 + level)
    basis = conditioning.modes(log)
    fit = meters.read(log, tape, basis)
    number = audit_record.sample(fit, 520 + level)
    header = audit_record.announce(log, number["initial_total"])
    if not header["valid"]:
        raise ValueError("failed preparation")
    dest = root / str(level)
    dest.mkdir(exist_ok=True, parents=True)
    (dest / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    (dest / "header.json").write_text(
        json.dumps(dict(header=header, sampler=number), indent=2, allow_nan=False)
        + "\n"
    )
    np.savez_compressed(dest / "meter.npz", **tape)
    np.savez_compressed(dest / "counts.npz", **clk)
    return number


if __name__ == "__main__":
    print(audit_record.small_control(), flush=True)
    for level in range(4):
        print(level, acquire(level), flush=True)
