"""Prepare released interference clocks on Unison Arc and extract the delivered comparisons."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from ... import angular, receive
from ..verify import digest
from . import beacon_replay, impulse, single

# Positive rotations use known long load histories. All other bookings are fresh.
# Distinct seeds within this experiment, with no subtraction between runs.
PLAN = {
    2: dict(forward=62031, back=63021, stand=63022, front=63023),
    4: dict(forward=62033, back=63041, stand=63042, front=63043),
    8: dict(forward=41004, back=63081, stand=63082, front=63083),
}
SCALE = 2**14
SAMPLES = 224


def sites(faces):
    """Five stations along five equivalent chains between degree-five corners."""
    edges = impulse.sides(faces)
    roots = np.flatnonzero(np.bincount(edges.ravel()) == 5)
    graph = csr_matrix((np.ones(len(edges)), edges.T), shape=(edges.max()+1,)*2)
    d = shortest_path(graph, directed=False, unweighted=True, indices=roots)
    first = np.flatnonzero(d[0, roots] == 8)[0]
    perm = angular.rotation(faces, int(roots[0]))
    rings = {}
    for step in PLAN:
        start, = np.flatnonzero((d[0] == step) & (d[first] == 8-step))
        ring = [int(start)]
        for _ in range(4):
            ring.append(int(perm[ring[-1]]))
        if len(set(ring)) != 5:
            raise ValueError("unresolved ring")
        rings[step] = ring
    return rings


def drives(values, modes, ring, kind):
    """Two openings set quadratures. No later drive is allowed."""
    if kind == "front":
        return [(1, ring[0], 2**18)]
    if kind not in ("forward", "back", "stand"):
        raise ValueError("unknown preparation")
    target = np.exp(2j*np.pi*np.arange(5)/5)
    drive = np.zeros((2, len(values)))
    for band, sign in ((1, -1), (2, 1)):
        if kind == "stand":
            band = 2
        if kind == "back":
            sign = -sign
        cols = slice(band**2, (band+1)**2)
        basis = modes[:, cols]
        eigenvalue = values[cols].mean()
        if np.ptp(values[cols]) > 1e-10 or not 0 < eigenvalue < 4:
            raise ValueError("unresolved response band")
        profile = basis @ (basis[ring].T @ target)
        profile /= profile[ring[0]]
        if not np.allclose(profile[ring], target, rtol=0., atol=1e-9):
            raise ValueError("unresolved first angular harmonic")
        start = -.5*profile.real-sign*np.sqrt(1/eigenvalue-.25)*profile.imag
        drive[0] += start
        drive[1] += profile.real-(1-eigenvalue)*start
    # Round to integral drives for platform-independent Collider replays.
    strength = np.rint(SCALE*drive).astype(int)
    return [(int(t+1), int(i), int(strength[t, i])) for t, i in zip(*strength.nonzero())]


def apparatus():
    log, tape, receipts = receive.both(1804)
    faces = log["faces"]
    response, _ = single.fit(faces, tape["rate"])
    values, modes = single.spectrum(response)
    rings = sites(faces)
    settings = {seed: drives(values, modes, rings[step], kind)
                for step, plan in PLAN.items() for kind, seed in plan.items()}
    return faces, rings, settings, receipts


def acquire(ldc, root, settings):
    def check(*args):
        return subprocess.check_output(["git", "-C", str(ldc), *args], text=True).strip()

    if check("rev-parse", "HEAD") != beacon_replay.KERNEL or check("status", "--porcelain"):
        raise ValueError("use a clean checkout of the registered Collider revision")
    root.mkdir(parents=True, exist_ok=False)
    cli = ldc/"tools"/"arc.mjs"
    # Pass the distributed launches through stdin to avoid platform argv limits.
    program = """
        import {readFileSync} from "node:fs";
        const {main} = await import(process.argv[1]);
        process.exitCode = main(JSON.parse(readFileSync(0, "utf8")));
    """
    for seed, pulses in settings.items():
        dest = str(root/str(seed))
        args = ["run", "3", str(seed), "--out", dest]
        for pulse in pulses:
            args.extend(["--pulse", ",".join(map(str, pulse))])
        subprocess.run(["node", "--input-type=module", "-e", program, cli.resolve().as_uri()],
                       input=json.dumps(args), text=True, check=True)
        subprocess.run(["node", str(cli), "verify", dest], check=True)


def extract(root, setup):
    faces, rings, settings, receipts = setup
    rows, data = [], {}
    for seed, pulses in settings.items():
        folder = root/str(seed)
        active, tape, pair = receive.both(seed, folder=folder)
        if (active["faces"] != faces or {0, 2}.issubset(active["final_loads"])
                or pair != json.loads((folder/"receipts.json").read_bytes())):
            raise ValueError("unmatched or unsettled observations")
        rate = tape["rate"]
        p = rate[:, :, 3]
        observed = [(t+1, i, p[t, i]) for t, i in zip(*p.nonzero())]
        if observed != [item for item in pulses if item[0] <= len(rate)]:
            raise ValueError("unexpected drive")
        samples = np.ascontiguousarray(rate[:SAMPLES, list(rings.values()), 1], dtype="<f8")
        data[str(seed)] = samples
        rows.append(dict(seed=seed, writes=len(rate), receivers=pair,
                         pulses=sha256(json.dumps(pulses).encode()).hexdigest(),
                         recordings=sha256(samples.tobytes()).hexdigest(),
                         files={name: digest(folder/name)
                                for name in ("home.json", "pass.npz", "versions.npz")}))
    return dict(law="Unison Arc", collider=beacon_replay.KERNEL, rings=rings, calibration=receipts,
                runs=rows), data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--collider", type=Path)
    args = parser.parse_args()
    setup = apparatus()
    if args.collider:
        acquire(args.collider, args.folder, setup[2])
    report, measurements = extract(args.folder, setup)
    (args.folder/"turns.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n",
                                         encoding="utf-8")
    np.savez_compressed(args.folder/"turns.npz", **measurements)
