"""Recompute the held profile tests at home 1279 without fitting.

Supply one L3 root (1020040 or 1130007). The independent Loom reader
predicts every omitted-drive measurement. The native calculation is
used only to check numerical agreement, never to score the curves.
"""

from collections import deque
from hashlib import sha256
from itertools import combinations
import json
from math import fsum, log, sqrt
from pathlib import Path
from statistics import NormalDist
import sys

import numpy as np

from ...chime import ports, sphere
from ...unison.round_screen.geometry import chart
from ...unison_loom import connection, reader
from ...unison_weave import law as weave
from ..transit import surveys

HERE = Path(__file__).parent
ALPHA = 0.01 / 42
RADIUS_MARGIN = sqrt(3) * NormalDist().inv_cdf(1 - ALPHA / 2)
N = 64
RULES = ("time", "steps", "arc", "chord", "steps_free", "arc_free", "chord_free")


def digest(a):
    return sha256(a.tobytes(order="C")).hexdigest()


def source(info, tape, row, layout):
    # Read each address from the higher home's word. Keep the earliest
    # odd movement where neither end has an appointment left that write.
    i, j = layout.pair.T
    words = sphere._codes(info).reshape(layout.n, -1, 3)
    gains = []
    start = None
    for t, appointments in enumerate(tape["lab"]):
        slots = appointments[j] == i[:, None]
        assert np.all(slots.sum(axis=1) == 1)
        high = words[j, t, slots.argmax(axis=1)].astype(int)
        gain = high // 27 - high // 3 % 3
        gains.append(gain)
        if t and start is None:
            odd = (high // 27 + high // 9 % 3) % 2 == 1
            eligible = slots[:, -1] & (appointments[i, -1] == j) & odd & (gain != 0)
            if eligible.any():
                start = t + 1
                edge = int(np.flatnonzero(eligible)[0])
                u, v = layout.pair[edge]
                b, a, d, c = (int(high[edge] // p % 3) for p in (27, 9, 3, 1))
                assert int(words[u, t, 2]) == 27 * a + 9 * b + 3 * c + d
                assert row["loads"] == [a, b, c, d]
                assert row["pair"] == [u, v] and row["gain"] == c - a
                assert row["label"] == start and row["edge"] == edge
        if start is not None and len(gains) == start + N - 1:
            break
    assert start is not None and start + N <= info["passes"]
    f = np.array(gains, dtype="<i2")
    x = (tape["lo"][0] - tape["hi"][0]).astype("<f8")
    assert digest(f) == row["current"] and digest(x) == row["contrast"]
    f[start - 1, edge] = 0
    return start, edge, f, x


def predict(geometry, layout, start, f, x, native=False):
    if native:
        mesh = connection.Mesh(geometry)
        port = weave.setup(geometry)[-1]
        z = np.expm1(1j * (np.sqrt(connection.S) * x / 2))[:, None, None]
        links = np.eye(5) + z * ports.P[port] + z.conj() * ports.Q[port]
    else:
        links = reader.pulses(ports.H[layout.port], x * np.sqrt(reader.S) / 2)
    e = np.zeros_like(links)
    opening, trace = [], []
    # The incoming field gives both readings. The last observation
    # needs no transaction words at its own label.
    for i in range(start + N):
        if native:
            loops, gradient = mesh.evaluate(links)
            quadratures = connection.channels(loops)
        else:
            quadratures, gradient = reader.loops_and_gradient(layout, links)
        if i >= start:
            opening.append(np.trace(e[:, :3, :3], axis1=1, axis2=2).imag)
            trace.append(quadratures)
        if i < len(f):
            if native:
                links, e = mesh.step(links, e, f[i], gradient)
            else:
                e = e + f[i, :, None, None] * reader.Y - reader.H * gradient
                links = links @ reader.drift(e)
    return np.array(opening), np.array(trace)


def ranges(faces, edge, source_corners):
    screen = chart(faces)
    ends = screen.edges
    assert ends[edge].tolist() == source_corners
    # Two-source breadth-first search on the actual corner graph.
    neighbours = [[] for _ in screen.xyz]
    for a, b in ends:
        neighbours[a].append(b)
        neighbours[b].append(a)
    distance = np.full(len(neighbours), -1)
    distance[source_corners] = 0
    queue = deque(source_corners)
    while queue:
        a = queue.popleft()
        for b in neighbours[a]:
            if distance[b] < 0:
                distance[b] = distance[a] + 1
                queue.append(b)
    assert distance.min() == 0 and np.sum(distance == 0) == 2
    centers = screen.xyz[ends[:, 0]] + screen.xyz[ends[:, 1]]
    centers /= np.sqrt(np.einsum("ij,ij->i", centers, centers))[:, None]
    ref = centers[edge]
    for coords, hops in ((centers, distance[ends].min(axis=1)), (screen.xyz, distance)):
        angle = np.arctan2(np.linalg.norm(np.cross(coords, ref), axis=1), coords @ ref)
        yield dict(
            time=np.zeros_like(angle),
            steps=hops / 10,
            arc=angle,
            chord=2 * np.sin(angle / 2),
        )


def assess(delta, distance, fits, report):
    # Keep the instrument columns together so each spatial point has
    # one prediction, repeated across its real quadratures by broadcasting.
    delta = delta.reshape(N, len(distance["time"]), -1)
    r = np.square(delta) - 3
    h = np.arange(1, N + 1)[:, None]
    pred = {}
    loss = {}
    errors = []
    for key in RULES:
        amp, b, m, w, eta = fits[key]
        assert 0 <= amp <= 25 and 0 <= b <= 64 and 0 <= m <= 100 and 0.25 <= w <= 32
        assert -0.95 <= eta <= 1 and (eta == 0 or key.endswith("_free"))
        if key == "time":
            assert m == 0
        d = distance[key.split("_")[0]][None, :]
        x = (b + m * d - h * (1 + eta * h / 128)) / w
        pred[key] = (amp / (1 + np.exp(x)))[:, :, None]
        loss[key] = float(np.mean((r - pred[key]) ** 2))
        errors.append(abs(loss[key] - report["loss"][key]))
    assert len(report["tests"]) == 21
    for (a, b), test in zip(combinations(RULES, 2), report["tests"], strict=True):
        assert (a, b) == (test["a"], test["b"])
        gap = loss[b] - loss[a]
        weight = pred[a] - pred[b]
        mx = float(abs(weight).max())
        projected = weight * delta
        radius = sqrt(float(np.sum(projected**2))) + RADIUS_MARGIN * mx
        # The same weight occurs once per independent real component.
        v = 18 * delta.shape[-1] * float(np.sum(weight**2)) + 12 * radius**2
        t = log(4 / ALPHA)
        half = (sqrt(8 * v * t) + 12 * mx * t) / delta.size
        errors.extend((abs(gap - test["gap"]), abs(half - test["width"])))
        assert test["result"] == int(gap > half) - int(gap < -half)
    assert np.all(np.isfinite(errors))
    return max(errors)


def run(root):
    info, tape, digest0 = surveys.open_survey(root, 1279)
    base = json.loads((HERE / "front.json").read_bytes())
    assert base["plan"] == sha256((HERE / "FRONT_PLAN.md").read_bytes()).hexdigest()
    assert base["alpha"] == ALPHA
    first = json.loads((HERE.parent / "transit" / "waiting.json").read_bytes())[
        "histories"
    ]["1020040"]
    if digest0 == first["manifest"]:
        seed = "1020040"
        row = json.loads((HERE / "early.json").read_bytes())["histories"][seed]
    else:
        seed = "1130007"
        manifest = json.loads((root / "manifest.json").read_bytes())
        assert set(manifest["cases"]) == {"shuttle/L3-1130007/quiet"}
        frozen = manifest["frozen"]
        assert {
            "FRESH_PLAN.md",
            "FRONT_PLAN.md",
            "EARLY_PLAN.md",
            "front.json",
        } <= frozen.keys()
        for name, sha in frozen.items():
            assert sha256((HERE / name).read_bytes()).hexdigest() == sha
        row = json.loads((HERE / "fresh.json").read_bytes())
    assert digest0 == row["manifest"]
    geometry = {
        k: info[k] for k in ("level", "faces", "neighbors", "partners", "ballots")
    }
    mesh = reader.layout(geometry)
    start, edge, f, x = source(info, tape, row, mesh)
    sl = slice(start, start + N)
    measured = ((tape["lo"][sl] + tape["hi"][sl]) / 2, tape["rate"][sl].copy())
    del info, tape
    independent = predict(geometry, mesh, start, f, x)
    native = predict(geometry, mesh, start, f, x, native=True)
    metrics = ranges(geometry["faces"], edge, row["corner"])
    for i, (name, d) in enumerate(zip(("electric", "loop"), metrics, strict=True)):
        if seed == "1020040":
            slot = base["checks"][seed][i]
            assert measured[i].size == slot["readings"]
            assert digest(measured[i].astype("<f8")) == slot["target"]
            report = base[name]
        else:
            report = slot = row[name + "_profile"]
        gap = sqrt(fsum(((native[i] - independent[i]) ** 2).ravel()) / 3)
        assert gap < 0.1 and abs(gap - slot["gap"]) < 1e-10
        error = assess(measured[i] - independent[i], d, base[name]["fits"], report)
        print(
            seed,
            name,
            "1279 numerical gap",
            gap,
            "largest loss, gap or width error",
            error,
            flush=True,
        )
        assert error < 1e-8


if __name__ == "__main__":
    (archive,) = sys.argv[1:]
    run(Path(archive))
