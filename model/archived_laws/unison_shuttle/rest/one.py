"""Reconstruct a signed pair, work and an optical bound from one sealed inbox."""

import json
import numpy as np
from scipy.stats import norm
from . import read, current, distance
from .. import records
from ..cycles import paths

KEY = "shuttle/L1-910326/quiet"
CUT = 5.0


def load(key, home):
    """Simulator archive to a single receiver. Only the delivered report leaves here."""
    root = read.ROOT
    if records.booking.digest(root / "manifest.json") != read.PIN:
        raise ValueError("unverified archive")
    folder = root / key
    files = json.loads((root / "manifest.json").read_bytes())["cases"][key]["files"]
    if any(records.booking.digest(folder / f) != h for f, h in files.items()):
        raise ValueError("wrong file")
    opening = json.loads((folder / "home.json").read_bytes())
    with (
        np.load(folder / "pass.npz") as meters,
        np.load(folder / "versions.npz") as book,
    ):
        return records.deliver(opening, dict(meters), dict(book), home)


def aperture(D, q, held):
    # H is the inverse of the detector covariance off the spatial constant.
    H = np.linalg.pinv(3.0 * D @ D.T, hermitian=True, rcond=1e-12)
    A = q - q.mean(0)
    w = A @ H
    np.testing.assert_allclose(w.sum(0), 0, atol=1e-11)
    information = float(np.sum(A * w))
    np.testing.assert_allclose(3 * np.sum((w @ D) ** 2), information)
    S = float(np.sum(w * (held @ D.T)))
    B = float(np.sum(w**2))
    if B <= 0:
        return None
    L = S - CUT * np.sqrt(information)
    floor = max(0.0, L) ** 2 / (B * len(q))
    return dict(
        I=information,
        S=S,
        B=B,
        L=L,
        floor=floor,
        energy_area=floor / 2,
        focusing=2 * floor / 3,
    )


def lower(row):
    return {k: z["value"] - CUT * z["se"] for k, z in row["score"].items()}


def decode(info, tape, home):
    """No archive path, pilot forecasts, other homes' inboxes or stored scores."""
    if "seed" in info:
        raise ValueError("expected receiver data")
    available = list(distance.extract(info, tape))
    rotations = [r for r in available if "turn" in r["classes"]]
    counts = dict(
        intervals=len(available),
        rotations=len(rotations),
        family_upper=16 * len(available) * norm.sf(CUT),
    )
    if not rotations:
        return counts
    best = max(rotations, key=lambda r: min(lower(r).values()))
    i, j = best["i"], best["j"]
    mesh, left, right, u, v, x = paths.arrangements(info, tape["lab"])
    D = np.zeros((mesh.n, len(mesh.pair)), int)
    for k, sign in enumerate([1, -1]):
        D[mesh.pair[:, k], np.arange(len(mesh.pair))] = sign
    q0 = np.array(info["initial_loads"]) - 1
    q = q0 + np.cumsum((x - u) @ D.T, axis=0)[i - 1 : j]
    assert np.all(abs(q).sum(1) == 2)
    held = (tape["lo"][i : j + 1] + tape["hi"][i : j + 1]) / 2
    readings = current.summarize([current.statistics(D, q0, q, held)])
    z = {k: r["z"] if (r := readings[k]) else None for k in current.TESTS}
    power = aperture(D, q, held)
    if power:
        np.testing.assert_allclose(power["S"] / np.sqrt(power["I"]), z["motion"])
    layers, cuts, events = current.trace(
        best, q, mesh, tuple(a[i:j] for a in (left, right, u, v, x))
    )
    geo = current.embed(info, best, layers, cuts, events)
    directions, _ = distance.directions(info["faces"])
    relative = current.RADIUS * (directions - directions[home])
    # The coordinate list is conditional on the chart and relative to this owner.
    views = {
        k: relative[idx].tolist() for k, idx in zip(current.SIGNS, cuts, strict=True)
    }
    return dict(
        **counts,
        i=i,
        j=j,
        moves=best["moves"],
        start=best["u"],
        end=best["v"],
        work=lower(best),
        z=z,
        residual_tail=readings["two_sided"],
        aperture=power,
        radius=current.RADIUS,
        tracks=geo,
        positions=views,
    )


def run(key=KEY, home=0):
    info, tape, _, seal = load(key, home)
    return dict(seal=seal, reading=decode(info, tape, home))


if __name__ == "__main__":
    data = run()
    (read.HERE / "one.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
    print(
        data["seal"],
        {k: v for k, v in data["reading"].items() if k not in ("tracks", "positions")},
    )
