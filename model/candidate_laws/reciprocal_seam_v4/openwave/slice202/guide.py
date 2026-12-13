"""Select consecutive holders on the certified long route, checking the actual mutual grants."""

import argparse
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
import numpy as np

from ...dynamics import _layers
from ..calibration.invariant import align
from .threshold import CELLS, CUT

FIRST, LENGTH = 9000, 2049
HERE = Path(__file__).resolve().parent
PIN = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"


def schedule(sites, priority):
    assert len(sites) == len(set(sites)) == LENGTH and len(priority) == LENGTH - 1
    assert all(a != b for a, b in pairwise(priority))
    order = sorted(range(len(priority)), key=priority.__getitem__)
    layers = _layers([(k, k + 1) for k in order])
    aligner, parity = align(priority)
    # Swapping independent visits leaves the sequence on every holder intact.
    before = [[order[i] for i in layer] for layer in layers] + aligner
    after = aligner + [range(j, LENGTH - 1, 2) for j in (parity, 1 - parity)]

    def records(plan):
        r = [[] for _ in sites]
        for layer in plan:
            used = set()
            for j in layer:
                for i in (j, j + 1):
                    assert i not in used
                    r[i].append(j)
                    used.add(i)
        return r

    assert records(before) == records(after)
    first = 640 + parity
    last = first + 2 * CELLS - 1 + 2 * CUT
    sweeps = (min(first, LENGTH - 1 - last) - 2) // 2
    return dict(
        sweep_counts=len(layers),
        prefix_counts=len(aligner),
        prefix_half_turns=sum(map(len, aligner)),
        first_parity=parity,
        initial_support=[first, last],
        initial_endpoints=[sites[first], sites[last]],
        certified_sweeps=sweeps,
        certified_local_counts=sweeps * len(layers),
    )


def read(path):
    raw = (path / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    ref = json.loads(raw)
    route = path / "level202-central-route.txt.gz"
    assert (
        sha256(route.read_bytes()).hexdigest()
        == ref["files"][path.name + "/" + route.name]["sha256"]
    )
    trail = np.loadtxt(route, dtype=np.int64)
    assert trail.shape == (13952, 4)
    assert np.array_equal(trail[:, 1], np.arange(13952, 0, -1))
    assert np.array_equal(trail[:-1, 3], trail[1:, 0])
    part = trail[FIRST : FIRST + LENGTH]
    sites = part[:, 0].tolist()

    def array(name, width, dtype="u1"):
        p = path / "material" / name
        assert p.stat().st_size == ref["files"][f"{path.name}/material/{name}"]["bytes"]
        return np.memmap(p, mode="r", dtype=dtype, shape=(ref["owners"], width))

    keys = array("keys.u64", 1, "<u8")[:, 0]
    idx = keys.searchsorted(np.asarray(sites, dtype="<u8"))
    assert np.array_equal(keys[idx], sites)
    assert (array("core-mask.u8", 1)[idx] == 1).all()
    rows = array("rows.u8", 48)[idx]
    links = array("neighbors.u32", 3, "<u4")[idx]
    rev = array("reverse.u8", 3)[idx]
    priority = []
    assert (rows[:, 47] == 1).all()
    for j, s in enumerate(part[:-1, 2]):
        t = int(rev[j, s])
        assert (
            links[j, s] == idx[j + 1]
            and links[j + 1, t] == idx[j]
            and rev[j + 1, t] == s
        )
        x, y = rows[j], rows[j + 1]
        assert (x[7] & (1 << s)) and (y[7] & (1 << t))
        assert (x[4 + s] >> 4) == (y[4 + t] >> 4) in (0, 1)

        def rank(r, k):
            return int.from_bytes(r[8 + 2 * k : 10 + 2 * k], "little")

        p = rank(x, s)
        assert p == rank(y, t) > 0
        priority.append(p)
    return dict(
        manifest_sha256=PIN,
        route_start=FIRST,
        source_offsets=sites,
        priorities=priority,
        schedule=schedule(sites, priority),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path", type=Path)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Require assertions")
    out = HERE / "guide.json"
    data = read(a.path)
    if a.write:
        out.write_text(json.dumps(data, indent=2) + "\n")
    assert data == json.loads(out.read_bytes())
    print(data["schedule"])
