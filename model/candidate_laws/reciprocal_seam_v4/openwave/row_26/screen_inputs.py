"""Freeze the two survey inputs. Replay needs only the compressed extract."""

from collections import deque
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FILE = HERE / "screen_inputs.json.gz"
OPTICS = "63c6cb768bd3eb93d5f6b9aa26b4e9287d5e57e1b4380d5100f50e90056149b2"
MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
EXTRACT = "651ddcd147f57e932978505d7e04bb4263a8e124f43615843d2daaa120d00b6c"
# Signed port calibration of the second home, rounded after the pilot solve.
# The replay tests it independently against the unit icosahedral Gram.
BANK = [
    [-0.44721359549996, 0.2763932022500216, 0.8506508083520583],
    [0.44721359549996, 0.7236067977499843, -0.5257311121191566],
    [0.44721359549996, -0.894427190999915, 0.0],
]


def routes(data, root):
    # Count signed visits to the three calibrated ports. No planar chart,
    # field phases or surface coordinate labels enter this integration.
    names, versions, ports, adj = (
        data[k] for k in ("names", "versions", "ports", "adjacent")
    )
    sign = 2 * (versions.astype(int) % 2) - 1
    start = int(np.searchsorted(names, root))
    assert names[start] == root and sign[start] == 1
    reached = {start: (0, 0, 0)}
    queue = deque([start])
    while queue:
        i = queue.popleft()
        for axis, port in enumerate((0, 2, 8) if sign[i] == 1 else (3, 1, 10)):
            (k,) = np.flatnonzero(ports[i] == port)
            j = int(adj[i, k])
            if j < 0:
                continue
            assert sign[j] == -sign[i]
            (back,) = np.flatnonzero(
                ports[j] == ((0, 2, 8) if sign[j] == 1 else (3, 1, 10))[axis]
            )
            assert adj[j, back] == i
            route = list(reached[i])
            route[axis] += int(sign[i])
            if j not in reached:
                reached[j] = tuple(route)
                queue.append(j)
            else:
                assert reached[j] == tuple(route)
    return {int(names[i]): v for i, v in reached.items()}


def extract(folder):
    raw = (folder / "pair_optics_source.json").read_bytes()
    assert sha256(raw).hexdigest() == OPTICS
    opt = json.loads(raw)
    meta = (folder / "slice.json").read_bytes()
    bookings = gzip.decompress((folder / "destinations.json.gz").read_bytes())
    assert sha256(meta).hexdigest() == opt["patch_sha256"]
    assert sha256(bookings).hexdigest() == opt["bookings_sha256"]
    source = json.loads(meta)["source"]
    book = json.loads(bookings)
    assert all(x["manifest_sha256"] == MANIFEST for x in [opt, source, book])
    with np.load(folder / "slice.npz", allow_pickle=False) as data:
        assert {k: sha256(v.tobytes()).hexdigest() for k, v in data.items()} == source[
            "patch"
        ]["array_sha256"]
        counts = routes(data, opt["observers"][1])
    selected = [book["reports"][i] for i in opt["ids"]]
    names = sorted({name for _, pair, _ in selected for name in pair})
    # Preserve the unordered receiver names separately from the signed arrivals.
    # Neither the lag, smearing width nor any terminal coordinates are exported.
    return {
        "input_sha256": OPTICS,
        "seed": source["seed"],
        "bank": BANK,
        "routes": [[name, *counts[name]] for name in names],
        "pairs": [pair for _, pair, _ in selected],
        "signs": [events for _, _, events in selected[1:]],
        **{
            k: opt[k]
            for k in (
                "release",
                "run",
                "manifest_sha256",
                "bookings_sha256",
                "patch_sha256",
                "domain",
                "observers",
                "refs",
                "digits",
                "ids",
                "ratios",
                "columns",
                "reverse_last",
            )
        },
    }


def read():
    raw = gzip.decompress(FILE.read_bytes())
    if sha256(raw).hexdigest() != EXTRACT:
        raise ValueError("Survey digest")
    return json.loads(raw)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    raw = json.dumps(extract(folder), separators=(",", ":"), sort_keys=True).encode()
    digest = sha256(raw).hexdigest()
    print(digest)
    if digest != EXTRACT:
        raise ValueError("Survey digest")
    FILE.write_bytes(gzip.compress(raw, mtime=0))
