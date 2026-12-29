"""Change the five opening marks only, then compare the complete deliveries."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE / "acquire.py"))
MOTION = runpy.run_path(str(HERE / "motion.py"))


def mount(graph, panel, origin, points):
    distance = LAB["mount"]["distances"]
    offsets = {u: [x, y, -x-y, -x, -y, x+y] for u, (x, y) in points.items()}
    ordered = distance(graph, origin, 12)
    rings = {}
    for radius in (4, 5, 6):
        candidates = {u: distance(graph, u, 2*(radius+2)) for u, n in ordered.items()
                      if n == 2*radius}
        rings[radius] = [min(u for u, dist in candidates.items() if all(
            dist.get(v) == 2*(radius+offsets[v][j]) for v in panel))
                         for j in range(6)]
    return dict(near=rings[4][:5], middle=rings[5][:5], far=rings[6][:5],
                held=[rings[4][j] for j in (0, 1, 5, 3, 4)],
                mixed=[rings[r][j] for j, r in enumerate((4, 6, 5, 4, 6))])


def collect(key):
    run, base, _ = MOTION["read"](key)
    a = LAB["prepare"](**base["options"])
    graph = {int(i): a.near[i].tolist() for i in np.flatnonzero(a.active)}
    panel = base["panel"]
    rooms = mount(graph, panel, base["origin"], MOTION["R"]["calibrate"](base))
    assert rooms["near"][:3] == base["beacons"]
    rows = []
    for reserve, sources, signature, words in run["rows"]:
        if reserve:
            continue
        stock = a.stock.copy()
        stock[1::2] = a.active[1::2]
        for u in sources:
            stock[u] -= 1
        trials = {}
        for label, marks in rooms.items():
            mask = np.zeros_like(a.mask)
            assert len(set(marks)) == 5
            mask[marks] = [1, 2, 4, 8, 16]
            opening = replace(a, sources=marks, stock=stock, mask=mask)
            bank = LAB["Settlement"](opening).advance()
            assert bank.settled
            reverse = LAB["Settlement"](opening).advance(reverse=True)
            fingerprint = bank.fingerprint()
            assert reverse.settled and reverse.fingerprint() == fingerprint
            if label == "near":
                order = bank.tape & 7
                for u, w in zip(run["near"], words, strict=True):
                    assert (bank.words(u)[:72] & 63).tobytes() == bytes.fromhex(w)
            else:
                assert np.array_equal(order, bank.tape & 7)
            trials[label] = [fingerprint, [bank.words(u)[:72].tobytes().hex() for u in panel]]
            del bank, reverse
        rows.append([sources, signature, sha256(order).hexdigest(), trials])
    return dict(law=LAB["VERSION"], options=base["options"], panel=panel, rooms=rooms, rows=rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    for key in ("3", "202"):
        result = collect(key)
        raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / f"timing-{key}.json.gz"
        if args.record:
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(target.read_bytes())
        print(key, sha256(raw).hexdigest(), target.stat().st_size, flush=True)
