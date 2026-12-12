"""Replay the singlet, vacancy packets, separate pulse histories and recoil tests."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ...row_13.uniform_release import measure as release
from ...row_13.uniform_source import measure as source
from ..neutral_landmark.measure import INDEX, MANIFEST
from ..sealed_transfer.measure import chart
from . import meter, pulse

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
require = release.require
PROBE = 37


def packet(station, words, tree, path, c):
    sites = tuple(path[:-1]) + (PROBE,)
    placed = source.move(station, words, sites, tree)
    slots = np.array(path)[meter.SLOTS]
    # Compare every signed material word. The displacement depends on its
    # charge assignment alone. Keep exactly one 10-position replay for each.
    grouped = {}
    census = Counter()
    signed = {}
    for (x, d, t), amp in placed.items():
        require(
            source.norm(amp) == 3 and x[PROBE] in (4, 5) and x[path[-1]] == 0,
            "Prepared probe and vacancy",
        )
        site = tuple(x[i] for i in sites)
        q = tuple(source.Q[j] for j in site)
        census[q] += 1
        if q not in grouped:
            grouped[q] = (x, d, t)
        require(grouped[q][1] == d, "Same charge writes")
        signed[site] = amp
    require(len(census) == 162 and set(census.values()) == {48}, "Every source word")
    # A weak flip sends the same singlet to the other sector up to one global sign.
    for labels, amp in signed.items():
        opposite = tuple(9 - x if x in (4, 5) else x for x in labels)
        require(signed[opposite] == amp, "Two singlets under simultaneous weak flip")
    moved = {}
    for q, obs in grouped.items():
        configurations = [obs]
        for j in reversed(range(9)):
            configurations.append(station.swap(configurations[-1], path[j : j + 2]))
        rows = list(reversed(configurations))
        for h, (x, _, _) in enumerate(rows):
            require(
                x[path[h]] == 0
                and tuple(x[i] for i in slots[h]) == tuple(obs[0][i] for i in path[:-1]),
                "Order of all nine",
            )
        moved[q] = np.array([d for _, d, _ in rows])
    digest = sha256()
    post = np.zeros((len(moved), 10, len(station.graph)), dtype=int)
    for n, q in enumerate(sorted(moved)):
        digest.update(np.asarray(moved[q], dtype="<i2").tobytes())
        post[n, :, PROBE] = q[-1]
        for h in range(10):
            post[n, h, slots[h]] = q[:-1]
    require(
        np.array_equal(
            post,
            np.array(station.q, dtype=int) + np.array([moved[q] for q in sorted(moved)]) @ c.D.T,
        ),
        "All delivered cuts",
    )
    return moved, digest.hexdigest()


def run(archive=None, ldc=None):
    hashes = {}

    def take(path):
        raw = path.read_bytes()
        hashes[str(path.relative_to(ROOT))] = sha256(raw).hexdigest()
        return raw

    take(HERE / "DESIGN.md")
    meta = json.loads(take(ROOT / "runs/manifest.json"))
    row = next(k for k in meta["runs"] if k["level"] == 1)
    sphere = ROOT / "runs" / row["archive"]
    take(sphere)
    require(
        hashes["runs/manifest.json"] == INDEX
        and hashes["runs/" + row["archive"]] == row["archive_sha256"],
        "Sphere and release",
    )
    columns = release.native_columns(ldc)
    old = json.loads(take(source.HERE / "readings.json"))
    require(
        old["level1_manifest_sha256"] == MANIFEST
        and old["sphere_sha256"] == row["archive_sha256"]
        and old["release"] == meta["release"] == "20261203-electric-seams-v1"
        and all(old[k] == columns[k] for k in ("reader_sha256", "wasm_sha256")),
        "Registered binary and archive",
    )
    g, c, _ = chart(sphere, json.loads(take(HERE.parent / "paired_work/full.json"))["chart"])
    if archive:
        mounted = source.Calendar(g, archive)
        require(
            sorted(source.enrollment(archive).edges) == sorted(g.edges)
            and all(np.array_equal(getattr(c, k), getattr(mounted, k)) for k in ("D", "C", "area")),
            "Independent chart",
        )
    paths = [
        p
        for a, L in nx.all_pairs_shortest_path_length(g, cutoff=9)
        for b, d in L.items()
        if d == 9
        for p in nx.all_shortest_paths(g, a, b)
        if PROBE not in p
    ]
    path = min(paths)
    s = source.Direct(g, source.Meter(g), columns, source.HOST, (0, 9))
    words = source.build(s)
    tree = source.spanning(s)
    require(sorted([sorted(e) for e in tree.edges]) == old["tree"], "Source tree")
    indices = [s.index(a, b)[0] for a, b in pairwise(path)]
    K, coeff, calibration = pulse.measure(c, indices)
    records = []
    for order in (path, path[::-1]):
        P = np.zeros((9, len(s.edges)))
        for t, (a, b) in enumerate(pairwise(order)):
            i, d = s.index(a, b)
            P[t, i] = d
        moves, signature = packet(s, words, tree, order, c)
        pair = []
        for sign in (0, 1):
            q = sorted(q for q in moves if q[-1] == -3 * sign)
            transfer = np.stack([moves[x] for x in q])
            charge = np.array(q)[:, :9]
            require(len(q) == 81 and np.all(charge.sum(axis=0) == 27 * sign), "Static source mean")
            pair.append(
                meter.analyse(charge, transfer, P, K, coeff if order == path else coeff[::-1], sign)
            )
        records.append(
            {
                "order": order,
                "writes_sha256": signature,
                "preparations": pair,
                "comparison": meter.compare(pair),
            }
        )
    return {
        "release": old["release"],
        "level1_manifest_sha256": MANIFEST,
        "wasm_sha256": columns["wasm_sha256"],
        "reader_sha256": columns["reader_sha256"],
        "inputs": hashes,
        "eligible_orientations": len(paths),
        "probe": PROBE,
        "pulse_meter": calibration,
        "per_stock_phases": meter.ANGLES,
        "trials": records,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    doc = run(args.archive, args.ldc)
    saved = HERE / "readings.json"
    payload = json.dumps(doc, indent=2) + "\n"
    if args.create:
        with saved.open("x") as out:
            out.write(payload)
    require(payload == saved.read_text(), "Changed readings")
    for row in doc["trials"]:
        print(
            row["order"],
            [x["neutral_over_positive_inverse_slope"] for x in row["comparison"].values()],
        )
