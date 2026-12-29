"""Mount three independent pulse rulers on matched settled openings."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE / "timing_acquire.py"))
M = LAB["MOTION"]


def rulers(graph, base):
    origin, panel = base["origin"], base["panel"]
    points = M["R"]["calibrate"](base)
    labels = LAB["mount"](graph, panel, origin, points)
    dist = M["M"]["distances"]
    offsets = {u: [x, y, -x-y] for u, (x, y) in points.items()}
    edge = {u: dist(graph, u, 20) for u, k in dist(graph, origin, 16).items() if k == 16}
    tips = [min(u for u, row in edge.items()
                if all(row.get(v) == 2*(8+offsets[v][j]) for v in panel))
            for j in range(3)]
    result = []
    for j in range(3):
        near = labels["near"]
        result.append([near[j], labels["far"][j], tips[j], near[(j+1) % 3], near[(j+2) % 3]])
    return result


def collect(key):
    run, base, _ = M["read"](key)
    graph = {int(u): row[0] for u, row in base["books"].items()}
    instruments = rulers(graph, base)
    shots = []
    for seed, flip in ((1477, False), (2411, True)):
        opts = dict(base["options"], seed=seed, reverse_priority=flip)
        a = LAB["LAB"]["prepare"](**opts)
        assert all(a.near[u].tolist() == graph[u] for u in graph)
        rows = []
        for reserve, sources, _, _ in run["rows"]:
            if reserve:
                continue
            stock = a.stock.copy()
            stock[1::2] = a.active[1::2]
            for u in sources:
                stock[u] -= 1
            readings = []
            for beacons in instruments:
                mask = np.zeros_like(a.mask)
                mask[beacons] = [1, 2, 4, 8, 16]
                shot = replace(a, sources=beacons, stock=stock, mask=mask)
                bank = LAB["LAB"]["Settlement"](shot).advance()
                fp = bank.fingerprint()
                assert bank.settled
                other = LAB["LAB"]["Settlement"](shot).advance(reverse=True)
                assert other.settled and other.fingerprint() == fp
                digest = sha256(bank.tape & 7).hexdigest()
                if readings:
                    assert digest == readings[0][1]
                readings.append([fp, digest, [bank.words(u)[:84].tobytes().hex()
                                              for u in base["panel"]]])
                del bank, other
            rows.append([sources, readings])
        shots.append([opts, rows])
        print("Checked", key, seed, len(rows), flush=True)
    return dict(law=base["law"], panel=base["panel"], instruments=instruments, shots=shots)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    for key in ("3", "202"):
        result = collect(key)
        raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / f"rate-{key}.json.gz"
        if args.record:
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(target.read_bytes())
        print(key, sha256(raw).hexdigest(), target.stat().st_size, flush=True)
