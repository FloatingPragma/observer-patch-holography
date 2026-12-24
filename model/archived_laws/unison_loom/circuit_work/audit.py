"""Audit the calculation using directed sides of the actual triangles."""

import json
from hashlib import sha256
from pathlib import Path
import numpy as np
from ...chime import sphere
from ...unison import observer
from .. import connection
from .opening import require
from .release import load, BOOKINGS, PIN, settle, compare
from .measure import read


def geometry(log):
    faces = np.array(log["faces"])
    primal = sorted(
        {tuple(sorted([a, b])) for row in faces for a, b in zip(row, np.roll(row, -1), strict=True)}
    )
    n = len(primal)
    edges = {e: k for k, e in enumerate(primal)}
    oriented = np.zeros((n, int(faces.max()) + 1), int)
    pending = set(edges)
    for row in faces:
        for i, j in zip(row, np.roll(row, -1), strict=True):
            pair = (min(i, j), max(i, j))
            if pair in pending:
                pending.remove(pair)
                oriented[edges[pair], i] = 1
                oriented[edges[pair], j] = -1
    # Bellman distances to 0 with unit link weights.
    distance = np.full(oriented.shape[1], 99)
    distance[0] = 0
    for _ in range(len(distance)):
        for i, j in primal:
            distance[i] = min(distance[i], distance[j] + 1)
            distance[j] = min(distance[j], distance[i] + 1)
    # The first directed face side has the opposite convention to the
    # instrument at corner zero. Fix that sign before opening any meters.
    f = -oriented @ np.minimum(4, distance)
    walk = [0, 15, 10, 24, 2]
    r = np.zeros(n, int)
    for i, j in zip(walk[:-1], walk[1:], strict=True):
        k = edges[tuple(sorted((i, j)))]
        r[k] = oriented[k, i]
    require(f @ f == 60 and r @ f == 4 and abs(r @ oriented).sum() == 2, "geometry")
    return oriented, f, r


def verify_case(folder, row, law):
    require(set(row["files"]) == {"home.json", "pass.npz", "versions.npz"}, "missing archive")
    for name, digest in row["files"].items():
        require(sha256((folder / name).read_bytes()).hexdigest() == digest, "archive")
    sample = load(folder)
    log, meter, _, _ = observer.delivered(*sample, who=40, corner_bundle=True)
    seed, direction, n, run = row["booking"]
    compare(sample, settle(law, tuple(row["booking"])), hands=True)
    report = read(sample, n, direction, run)
    for field, value in report.items():
        if field in ("four", "all"):
            require(value.keys() == row[field].keys(), "meter keys")
            for key, x in value.items():
                np.testing.assert_allclose(x, row[field][key], atol=1e-8, rtol=0)
        elif isinstance(value, float):
            np.testing.assert_allclose(value, row[field], atol=1e-8, rtol=0)
        else:
            require(value == row[field], field)
    C, f, r = geometry(log)
    f, r = direction * f, direction * r
    coeff = abs(C.T @ f)
    bound = float(coeff @ (4.8 / abs(C).sum(axis=0)))
    require(abs(bound - 35.2) < 1e-10, "wrong force cap")
    # Recover the gain separately from consecutive words at each lower home.
    mesh = connection.Mesh(log)
    raw = sphere._codes(log).reshape(len(log["faces"]), -1, 3)
    gain = []
    for i, j in mesh.ends:
        w = raw[i, :n, log["partners"][i].index(j)].astype(int)
        gain.append(w // 3 % 3 - w // 27)
    gain = np.array(gain).T
    require(np.all(gain == (f if run else 0)), "gain")
    for key, a in (("four", r), ("all", f)):
        np.testing.assert_allclose(meter["close"][n - 1] @ a, row[key]["close"], atol=1e-10, rtol=0)
        np.testing.assert_allclose(
            ((meter["hi"][n] + meter["lo"][n]) / 2) @ a,
            row[key]["next_open"],
            atol=1.0e-10,
            rtol=0,
        )
    # This part uses the numerical field recurrence. It is an audit of the
    # finite proof and cannot serve as an independent detector.
    from ...unison_weave.law import setup
    from ...chime import ports

    z = (meter["lo"][0] - meter["hi"][0]) / np.sqrt(12.0)
    links = np.stack([ports.pulse(i, x) for i, x in zip(setup(log)[-1], z, strict=True)])
    e = np.zeros_like(links)
    for g in gain:
        grad = mesh.force(links)
        kick = connection.central(grad) / 3
        require(abs(kick @ f) <= bound + 1e-8, "loop projection")
        links, e = mesh.step(links, e, g, grad)
    if run:
        value = connection.central(e) @ gain[0]
        require(value >= 24.8 * n - 1e-7, "current floor")
        kinetic = (np.abs(e) ** 2).sum() / 10
        require(kinetic >= value**2 / 720 - 1e-7, "field floor")
        return float(value), float(kinetic)


def verify(folder):
    folder = Path(folder)
    book = json.loads((folder / "manifest.json").read_bytes())
    law = folder.name
    require(law in ("spindle", "loom") and book["law"] == "Unison " + law.capitalize(), "law")
    require(
        book["kernel"] == PIN and [tuple(x["booking"]) for x in book["releases"]] == BOOKINGS,
        "bookings",
    )
    out = []
    for booking, row in zip(BOOKINGS, book["releases"], strict=True):
        expected = str(booking[0]) + ("-circuit" if booking[-1] else "-hold")
        require(row["folder"] == expected, "folder")
        out.append(verify_case(folder / expected, row, law))
    return out


if __name__ == "__main__":
    import sys

    for root in sys.argv[1:]:
        print("Calculation on", root, "The final law remains open.")
        print(verify(root))
