"""What angular ranges can the private Arc hand assign to signal markers?"""

import argparse
import json
from pathlib import Path

import numpy as np

from ... import receive, transit
from ..verify import RELEASE, digest
from . import archive, width


def full_delivery(root, level, seed):
    key = f"L{level}-{seed}"
    entry = archive.index(root, archive.PULSE, RELEASE)[key]
    run = archive.manifest(root, entry)
    if (run["level"] != level or run["seed"] != seed or not run["complete_sphere"]
            or not run["settled"] or run["release"] != RELEASE):
        raise ValueError("different pulse preparation")
    # Allow byte-identical copies from the quiet archive or deposited runs.
    def locate(name):
        for folder in (root / key, root / "unforced" / key, receive.ROOT / str(seed)):
            path = folder / name
            if path.is_file() and digest(path) == run["files"][name]:
                return path
        raise ValueError(f"{key} missing or changed {name}")

    log = json.loads(locate("home.json").read_bytes())
    with np.load(locate("pass.npz"), allow_pickle=False) as data:
        raw = dict(data)
    with np.load(locate("versions.npz"), allow_pickle=False) as data:
        versions = dict(data)
    receivers = [0, len(log["faces"])-1]
    packets = [receive.observer.delivered(log, raw, versions, i, corner_bundle=True)
               for i in receivers]
    active, tape, signs, first = packets[0]
    last = packets[1][-1]
    if (dict(first=first, last=last) != run["receipts"]
            or first["active_sha256"] != last["active_sha256"]
            or active["passes"] != entry["passes"] or active["level"] != level
            or {0, 2}.issubset(active["final_loads"])):
        raise ValueError("unmatched pulse receipts")
    receive.loads(active, tape)
    info = dict(run=key, manifest=entry["sha256"], receivers=receivers,
                active=first["active_sha256"], writes=active["passes"])
    return active["faces"], tape, signs, info


def delivery(root, level, seed):
    faces, tape, signs, info = full_delivery(root, level, seed)
    return faces, tape["rate"], signs, info


def markers(series, source, threshold):
    """Report the latest completion or retain all missing sites."""
    missed = []
    latest = 0
    sites = []
    for address, trace in enumerate(series.T):
        if address == source:
            continue
        hit = transit.mark(trace, threshold)
        if hit is None:
            missed.append(address)
            continue
        confirmed = hit[0]+1
        if confirmed > latest:
            latest = confirmed
            sites = [address]
        elif confirmed == latest:
            sites.append(address)
    return dict(threshold=threshold, missed=len(missed), last=latest or None,
                sites=sites)


def assess(level, faces, bundle, signs):
    source = faces[0][0]
    launch = bundle[:, :, 3]
    if np.count_nonzero(launch) != 1 or launch[0, source] <= 0 or len(bundle) != len(signs):
        raise ValueError("one positive launch in the first opening required")
    n = 2**level
    even = width.panel(signs, n, 5)
    odd = width.panel(signs, n, 5, odd=True)
    windows = (even, odd)
    limits = None if even is None else [panel["limit"] for panel in windows]
    results = {}
    for key, channel, threshold in (("rate", 1, 512), ("low", 1, 256),
                                    ("high", 1, 1024), ("pin", 2, 64)):
        reading = markers(bundle[:, :, channel], source, threshold)
        last = reading["last"]
        if not reading["missed"] and limits and last and last <= 10*n+1:
            reading["upper"] = [last*d for d in limits]
        results[key] = reading
    return dict(source=source, stations=bundle.shape[1]-1, even=even, odd=odd, markers=results)


def run(root):
    rows = []
    for level, seed in archive.RUNS:
        faces, bundle, signs, info = delivery(root, level, seed)
        rows.append(dict(**info, **assess(level, faces, bundle, signs)))
    return dict(law="Unison Arc", release=archive.PULSE, risk=width.RISK, runs=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.archive), indent=2, allow_nan=False)
                           + "\n", encoding="utf-8")
