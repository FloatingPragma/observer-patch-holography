"""An externally routed seven-crossing experiment with four pulse controls."""

from pathlib import Path
from dataclasses import dataclass
import numpy as np
import sys
import json
import zipfile
from hashlib import sha256
from concurrent.futures import ProcessPoolExecutor
from ..unison_induction.records import require, require_pair
from .law import settle, receive
from .release import Coil
from ..unison_induction.forecast import natural
from ..unison_induction.release import pack, restore
from ..unison_induction.law import collider, KERNEL
from ..unison_loom.connection import Mesh, central
from ..unison_weave.law import setup
from ..chime import ports

FIT = 2.6131362721631897
N = 7
MODES = ["ordinary", "feedback", "reversed", "gain"]


@dataclass(frozen=True)
class Shuttle(Coil):
    mode: str = "ordinary"

    def open(self, loads, ballot, settings):
        super().open(loads, ballot, settings)
        loads[16], loads[11] = 1, 0

    def offers(self, t, ends, lo, hi):
        if t >= N:
            raise ValueError("late report")
        s = 1 if t % 2 == 0 else -1
        target = 6 if s == 1 else 0
        for k, (i, j) in enumerate(ends):
            win = None
            if (i, j) == (0, 6):
                win = target
                if t > 0 and self.mode != "ordinary":
                    mean = (lo[k] + hi[k]) / 2
                    previous = 1 if s == -1 else 0
                    c = mean - previous - s if self.mode != "gain" else -s
                    mag = (s * c / 6 + FIT / 2 + (np.pi / 2 if self.mode == "reversed" else 0)) % np.pi
                    lo[k], hi[k] = mean - s * np.sqrt(3) * mag, mean + s * np.sqrt(3) * mag
            elif (i, j) == (6, 16):
                win = 6
            elif (i, j) == (11, 16):
                win = 11 if t == N - 2 else 16
            elif target in (i, j):
                win = target
            elif 11 in (i, j):
                win = i + j - 11
            elif 16 in (i, j) and t == N - 2:
                win = i + j - 16
            if win is not None and (lo[k] > hi[k]) != (win == i):
                lo[k], hi[k] = hi[k], lo[k]


def read(sample):
    d = receive(sample, "minus", (0, 6, 16))
    require_pair(d)
    m = Mesh(d["log"])
    e = m.ends.tolist().index([0, 6])
    g = d["gains"]
    require(g.shape == (N, 30) and np.array_equal(g[:, e], [-1, 1, -1, 1, -1, 1, -1]), "wrong route")
    series = d["series"]
    z = (series["lo"] - series["hi"]) / np.sqrt(12)
    link = np.stack([ports.pulse(i, x) for i, x in zip(setup(d["log"])[-1], z[0], strict=True)])
    E = np.zeros_like(link)
    p = []
    for t in range(N):
        s = (-1) ** t
        require(s * z[t, e] < 0, "wrong polarity")
        link, E = m.step(link, E, g[t])
        c = float(central(E)[e])
        a = -2 * s * z[t, e] - natural(-1)
        p.append([float((1 + np.cos(a - s * c / 3)) / 2), float((1 + np.cos(a)) / 2)])
    [(hit, which)] = np.argwhere(d["hands"] > 0)
    lost = int(hit) + int(hit == N - 1 and which == 6)
    require(which == (6 if lost % 2 else 0), "bad detector")
    return dict(crossings=lost, forecast=p)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def one(job):
    root, folder, mode, start = job
    path = folder / f"{mode}-{start}.zip"
    cfg = Shuttle(0, mode)
    rows = []
    with collider(root) as forward, zipfile.ZipFile(path, "x", zipfile.ZIP_DEFLATED) as z:
        for i in range(start, start + 64):
            raw = pack(settle(0, i, "minus", forward, cfg))
            require(raw == pack(settle(0, i, "minus", fixture=cfg)), "replay")
            z.writestr(f"{i}.npz", raw)
            rows.append(read(restore(raw)))
    return path.name, digest(path), rows


def run(root, folder, workers):
    folder.mkdir(exist_ok=False)
    plan = dict(kernel=KERNEL, law="Unison Crossing", status="The final law remains open.", phase=FIT)
    jobs = [
        (root, folder, name, 29700000 + 1000 * i + 64 * j)
        for i, name in enumerate(MODES)
        for j in range(2 if name == "reversed" else 8)
    ]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        out = list(pool.map(one, jobs))
    plan["files"] = {a: b for a, b, c in out}
    readings = {a: c for a, b, c in out}
    plan["result"] = evaluate(readings)
    (folder / "manifest.json").write_text(
        json.dumps(plan, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    return plan["result"]


def score(group):
    # Every stopped trajectory contributes trials only up to the first loss.
    p = np.asarray([r["forecast"] for r in group])
    n = np.asarray([r["crossings"] for r in group])
    step = np.arange(N)[None, :]
    active = step <= n[:, None]
    success = (step < n[:, None])[active]
    true, static = p[active].T

    def log(a):
        return float(np.log(np.where(success, a, 1 - a)).sum())

    counts = np.bincount(n, minlength=N + 1)
    check = []
    for i in range(N):
        ps = p[active[:, i], i, 0]
        hits = int((n > i).sum())
        check.append(
            [
                len(ps),
                hits,
                float(ps.sum()),
                float((hits - ps.sum()) / np.sqrt(ps @ (1 - ps))) if len(ps) else None,
            ]
        )
    return dict(
        n=len(n),
        transfers=counts.tolist(),
        finished=int(counts[-1]),
        check=check,
        fair=log(true) - log(0.5),
        frozen=log(true) - log(static),
    )


def evaluate(data):
    from scipy.special import dawsn
    from scipy.stats import fisher_exact

    results = {
        m: score([row for name, g in data.items() if name.split("-")[0] == m for row in g])
        for m in MODES
    }

    def contrast(m):
        return [results[m]["finished"], results[m]["n"] - results[m]["finished"]]

    a = (1 + np.hypot(np.exp(-2.0), 2 * dawsn(np.sqrt(2.0)) / np.sqrt(np.pi))) / 2
    return dict(
        panels=results,
        bound=float(a),
        six=float(a**6),
        tail={
            m: float(fisher_exact([contrast(m), contrast("feedback")]).pvalue)
            for m in MODES
            if m != "feedback"
        },
    )


if __name__ == "__main__":
    print("Unison Crossing. The final law remains open.")
    print(json.dumps(run(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])), indent=2))
