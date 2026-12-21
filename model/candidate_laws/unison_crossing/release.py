"""Fixed source and isolated motion experiment on Level 0."""

from dataclasses import dataclass
from hashlib import sha256
import sys, json, zipfile
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from .law import settle, receive
from ..unison_induction.law import collider, KERNEL
from ..unison_induction.records import require, require_pair
from ..unison_induction.release import pack, restore
from ..unison_loom.connection import Mesh, central, Y
from ..unison_weave.law import setup
from ..chime import ports
from ..unison import observer

CYCLE = (0, 6, 16, 7, 4, 0)
CURRENTS = (-6, -3, 0, 3, 6)


def circuit(ends):
    cut = np.zeros(len(ends))
    for a, b in zip(CYCLE[:-1], CYCLE[1:], strict=True):
        cut[ends.tolist().index(sorted((a, b)))] = 1 if a < b else -1
    return cut


@dataclass(frozen=True)
class Coil:
    value: int
    earlier = False

    def open(self, loads, ballot, settings):
        loads[:] = 1
        loads[0], loads[16] = 2, 0
        ballot[:] = np.arange(20)
        ballot[[6, 0, 16, 19, 18, 17]] = [19, 18, 17, 6, 0, 16]
        settings[:] = 0
        settings[0] = 1

    def offers(self, t, ends, lo, hi):
        k = ends.tolist().index([0, 6])
        if t == 0 and lo[k] > hi[k]:
            lo[k], hi[k] = hi[k], lo[k]

    def coil(self, mesh, electric):
        field = circuit(mesh.ends) * self.value
        a, b = mesh.ends.T
        assert np.all(np.bincount(a, field, 20) == np.bincount(b, field, 20))
        electric[:] = field[:, None, None] * Y


# Opening view only. Test forecast c = f + g - H*force. The coil
# term f is calibrated separately and is never passed here.
def prefix(graph, lo, hi):
    mesh = Mesh(graph)
    edge = mesh.ends.tolist().index([0, 6])
    z = (lo - hi) / np.sqrt(12)
    require(z[edge] < 0, "bad orientation")
    links = np.stack([ports.pulse(i, x) for i, x in zip(setup(graph)[-1], z, strict=True)])
    continuous = -1 - central(mesh.force(links))[edge] / 3
    return [float(z[edge]), float(continuous), float(circuit(mesh.ends) @ (lo + hi) / 10)]


def read(sample, arm):
    d = receive(sample, arm)
    require_pair(d, vacancy=16)
    require(len(d["lab"]) == 1, "did not settle in one report")
    h = d["hands"][0]
    graph = {k: d["log"][k] for k in ("neighbors", "faces", "level", "partners", "ballots")}
    series = d["series"]
    z, c0, estimate = prefix(graph, series["lo"][0], series["hi"][0])
    require(h[6] == -h[0] != 0, "missing outcome")
    require((d["loads"][1] == 1).all(), "open load")
    p = list(observer.packets(*sample))
    q0 = -1 - p[0]["close"][0].sum()
    q6 = np.where(np.asarray(p[6]["neighbors"]) > 6, 1, -1) @ p[6]["close"][0]
    electric = p[0]["close"][0, p[0]["neighbors"].index(6)]
    return [z, c0, estimate, int(h[6] > 0), float(q0), float(q6), float(electric)]


def jobs():
    # The repeat uses a separate range after the initial calibration.
    pos = 29500000
    for name in ("cal", "minus", "plus", "neutral", "idle", "frozen"):
        for f in CURRENTS:
            n = (1024 if f == 0 else 512) if name == "minus" else 128
            yield name, f, pos, n
            pos += 2000

    yield "repeat", 0, 29600000, 4096


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def one(job):
    root, folder, group, f, start, n = job
    arm = group if group not in ("cal", "repeat") else "minus"
    path = folder / f"{group}_{f}_{start}.zip"
    rows = []
    with collider(root) as forward, zipfile.ZipFile(path, "x", zipfile.ZIP_DEFLATED) as out:
        for i in range(start, start + n):
            job = Coil(f)
            raw = pack(settle(0, i, arm, forward, job))
            if raw != pack(settle(0, i, arm, fixture=job)):
                raise ValueError("replay")
            out.writestr(f"{i}.npz", raw)
            rows.append(read(restore(raw), arm))
    return path.name, digest(path), rows


def release(root, folder, workers):
    folder.mkdir(exist_ok=False, parents=True)
    work = [
        (root, folder, name, f, start + j, min(128, n - j))
        for name, f, start, n in jobs()
        for j in range(0, n, 128)
    ]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        out = list(pool.map(one, work))
    readings = {(g, f): [] for g, f, *_ in jobs()}
    for (name, _, values), (_, _, arm, f, _, _) in zip(out, work, strict=True):
        readings[arm, f].extend(values)
    from .score import estimate

    data = dict(
        law="Unison Crossing",
        status="The final law remains open.",
        kernel=KERNEL,
        numpy=np.__version__,
        bookings=list(jobs()),
        files={a: b for a, b, _ in out},
        result=estimate(readings),
    )
    (folder / "manifest.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    return data["result"]


if __name__ == "__main__":
    print("Unison Crossing. The final law remains open.")
    print(json.dumps(release(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])), indent=2))
