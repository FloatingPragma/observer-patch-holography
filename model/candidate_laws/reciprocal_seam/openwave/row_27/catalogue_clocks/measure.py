"""An offset-free comparison on the two deposited radius-3,000 electric histories."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import sympy as sy

from .clock import certify, require, spectra, synchronize, transform, NEAR, FAR

HERE = Path(__file__).resolve().parent
CENSUS = HERE.parents[2] / "particles/observer_census"


def readers():
    # Reuse the authenticated loader of the deposited receiver instrument.
    prior = sys.path[:]
    try:
        sys.path.insert(0, str(CENSUS / "field"))
        import detector

        require(
            Path(detector.__file__).resolve() == CENSUS / "field/detector.py",
            "Wrong loader",
        )
        return detector
    finally:
        sys.path[:] = prior


def increments(chart, data):
    n, f = [], []
    prev = None
    for t, line in enumerate(data.splitlines()):
        item = json.loads(line)
        require(item["tick"] == t, "Discontinuous input")
        values = [int(v, 16) for v in item["outward_numerators_hex"]]
        require(
            values == [-int(v, 16) for v in item["peer_numerators_hex"]],
            "Endpoint mismatch",
        )
        if prev is not None:
            n.append(values[0] - 9 * prev[0])
            f.append(values[1] - 9 * prev[1])
        prev = values
    require(len(n) == chart["ticks"] == 3000, "Short trace")
    return n, f


def station(n, f):
    """Compare directed changes at the two ends of seam 52."""
    j = next((i for i, v in enumerate(n) if v), None)
    k = next((i for i, v in enumerate(f) if v), None)
    if j is None or k is None:
        require(not any(n) and not any(f), "Unexpected silence")
        return None
    return dict(
        first=[j + 1, k + 1],
        at_later_sample=[
            str(Q(int(v), 9 ** (k + 1))) for v in (n[k], -n[k] - f[k], f[k])
        ],
    )


def replay(ldc, edges, faces, opening, photon, n, f):
    """Same electric transfer on different backgrounds and a stationary slot switch."""
    require(
        edges[71] == tuple(photon["source"]["owners"]) and opening[71] == -3,
        "Source registration",
    )
    delta = opening * 0
    delta[71] = -3
    cases = {"0": delta * 0, "43": -delta, "40": delta - opening, "17": -opening}
    payload = dict(
        collider=str(ldc),
        edges=edges,
        faces=faces,
        opening=opening.tolist(),
        steps=128,
        tests={k: v.tolist() for k, v in cases.items()},
    )
    obj = json.loads(
        subprocess.check_output(
            ["node", CENSUS / "field/replay.mjs"], input=json.dumps(payload).encode()
        )
    )
    require(obj["sha256"] == photon["collider_sha256"], "Collider change")
    report = {}
    changes = {}
    for label, values in obj["readings"].items():
        rows = np.array([[int(v) for v in row] for row in values], dtype=object)
        v = rows[1:] - 9 * rows[:-1]
        x, y = v[:, 51], v[:, 1]
        require(
            np.array_equal(v[:, 53], y)
            and np.array_equal(v[:, 105], -x)
            and np.array_equal(v[:, 52], -x - y),
            "Changed side",
        )
        # Stationary owner alternates slots. A receiver alternating endpoints can
        # read the same sequence, or track N by correcting the second polarity.
        require(
            np.array_equal(v[1::2, 53], y[1::2])
            and np.array_equal(-v[1::2, 105], x[1::2]),
            "Reframing",
        )
        if label == "0":
            require(
                x.tolist() == n[:128] and y.tolist() == f[:128],
                "Missed archived samples",
            )
        a = transform(x.tolist(), NEAR)
        b = transform(y.tolist(), FAR)
        require(a == b, "Local clocks disagree")
        keys = [
            "".join("+" if k > 0 else "-" for k in a[j : j + 100]) for j in range(21)
        ]
        if label == "17":
            require(not any(a), "Blank signal")
        else:
            require(len(set(keys)) == 21 and all(a), "Repeated short-run signal")
        report[label] = dict(
            clock_sightings=len(set(keys)) if any(a) else 0,
            sighting=station(x.tolist(), y.tolist()),
        )
        changes[label] = v
    require(
        np.array_equal(changes["0"] - changes["43"], changes["40"] - changes["17"]),
        "Different transfer",
    )
    return dict(
        appointments=128,
        compared_contacts=len(edges),
        shots=report,
        source=photon["source"],
        collider_sha256=obj["sha256"],
    )


def run(archive=None, collider=None):
    reg = readers()
    cfg, chart, read = reg.load(archive or reg.MOUNT)
    edges, faces, opening, c = reg.incidence(chart)
    old, *_ = reg.listeners(chart, edges, c)
    require(old == [51, 1], "Different listener pair")
    metadata = dict(
        run=reg.RUN,
        release=reg.RELEASE,
        manifest_sha256=reg.MANIFEST,
        chart_sha256=cfg["files"][reg.RUN + "/face-field/manifest.json"]["sha256"],
        trace_sha256=cfg["files"][reg.RUN + "/face-field/ticks.ndjson"]["sha256"],
    )
    for name in ["rest_term", "photon"]:
        prior = json.loads((CENSUS / "free_modes" / name / "readings.json").read_text())
        require(
            all(prior[k] == v for k, v in metadata.items()), "Different archived runs"
        )
    n, f = increments(chart, read("ticks.ndjson"))
    g = certify(sy.Matrix(c.tolist()))
    return dict(
        **metadata,
        listeners={i: edges[i] for i in (51, 1, 52, 53, 105)},
        spectrum=spectra(g, n, f),
        clock=synchronize(n, f),
        replay=replay(collider or reg.COLLIDER, edges, faces, opening, prior, n, f),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = (
        json.dumps(run(args.archive, args.collider), indent=1, allow_nan=False) + "\n"
    )
    if args.verify:
        require(
            result == (HERE / "measurements.json").read_text(),
            "Changed clock experiment",
        )
        print(
            "Verified the archived pair, independent origins, sign words, mixed frames and four Collider replays."
        )
    else:
        print(result, end="")
