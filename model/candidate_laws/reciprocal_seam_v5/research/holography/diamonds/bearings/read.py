"""Check both ends of the Level 202 distance test and their actual port labels."""

import json
from pathlib import Path

import numpy as np

from ...band import orientation
from ...receivers import stream

HERE = Path(__file__).resolve().parent
FILES = ("keys.u64", "neighbors.u32", "ports.u8")


def pinned():
    run = stream.read_verified("manifest.json", stream.PIN, stream.ROOT)
    pins = {
        name: run["files"][f"{stream.SLICE}/material/{name}"]["sha256"]
        for name in FILES
    }
    return pins


def extract(root):
    folder = root / stream.SLICE / "material"
    pins = pinned()
    assert __debug__
    for f, h in pins.items():
        assert stream.digest(folder / f) == h
    keys = np.memmap(folder / FILES[0], mode="r", dtype="<u8")
    nb = np.memmap(folder / FILES[1], mode="r", dtype="<u4").reshape(-1, 3)
    ports = np.memmap(folder / FILES[2], mode="r", dtype="u1").reshape(-1, 3)
    assert len(ports) == len(nb) == len(keys)
    idx = keys.searchsorted(stream.PANEL)
    assert np.array_equal(keys[idx], stream.PANEL)
    assert np.array_equal(nb[idx[0]], idx[1:4]) and np.array_equal(
        nb[idx[4], :2], idx[5:7]
    )
    return {
        "manifest_sha256": stream.PIN,
        "files": pins,
        "keys": keys[idx].tolist(),
        "indices": idx.tolist(),
        "ports": ports[idx].tolist(),
        "adjacent": keys[nb[idx]].tolist(),
    }


def verify(data):
    assert data["files"] == pinned() and data["manifest_sha256"] == stream.PIN
    assert tuple(data["keys"]) == stream.PANEL
    pairs, dist, hist = stream.inputs()
    assert tuple(data["adjacent"][0]) == stream.PANEL[1:4]
    assert tuple(data["adjacent"][4][:2]) == stream.PANEL[5:]
    for i, j in ((0, 1), (0, 2), (0, 3), (4, 5), (4, 6)):
        assert dist[i, j] == dist[j, i] == 1
        assert (
            data["adjacent"][i][pairs[stream.PANEL[i], stream.PANEL[j]][1]]
            == stream.PANEL[j]
        )
    assert (
        all(dist[i, 5] == dist[5, i] == 3726 for i in (1, 2, 3))
        and dist[0, 6] == dist[6, 0] == 3729
    )
    assert min(hist[k]["productive_ticks"] for k in stream.PANEL) >= 3729
    triad = data["ports"][0]
    assert data["ports"][4] == triad
    code, _, pin = orientation.calibration()
    for label in (30, 31):
        x = orientation.decode(code[label])[0][triad]
        assert (
            np.max(abs(x @ x.T - ((1 + 1 / np.sqrt(5)) * np.eye(3) - 1 / np.sqrt(5))))
            < 1e-10
        )
    assert triad == [10, 3, 1]
    # Independent raw adjacency class of all three port pairs.
    from model.executable_model.carrier import CELL_SEAMS

    edges = {tuple(sorted(z)) for z in CELL_SEAMS}
    for a in triad:
        for b in triad:
            if a != b:
                assert tuple(sorted((a, b))) not in edges
                assert any(
                    tuple(sorted((a, j))) in edges and tuple(sorted((b, j))) in edges
                    for j in range(12)
                )
    return {
        "ports": triad,
        "calibration": pin,
        "near_to_minus": dist[1:4, 5].tolist(),
        "centre_to_plus": int(dist[0, 6]),
        "gap": 2,
        "width_max": 1.89,
    }


if __name__ == "__main__":
    import sys

    data = extract(Path(sys.argv[1]))
    result = verify(data)
    print(result)
    (HERE / "receipt.json").write_text(
        json.dumps({"archive": data, "check": result}, indent=2) + "\n"
    )
