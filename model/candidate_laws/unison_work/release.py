"""Complete releases and terminal matches at the three receivers."""

from pathlib import Path
import numpy as np
from hashlib import sha256
import sys
import json
import zipfile
from concurrent.futures import ProcessPoolExecutor
from ..unison_crossing import law as crossing
from ..unison_crossing.shuttle import Shuttle, score as score_transfers
from ..unison_induction import law as induction, records as ind
from ..unison_induction.release import pack, restore
from ..unison_induction.isolated import Pair
from ..unison_induction.capacity import first_limit
from ..unison_induction.records import require, require_pair
from ..unison_loom.connection import Mesh, central
from ..unison_weave.law import setup
from ..chime import ports
from . import law


class Free(Pair):
    levels = (0, 1)

    def coil(self, mesh, electric):
        pass


def score(sample, group, arm):
    receive = dict(work=law.receive, crossing=crossing.receive, induction=ind.receive)[group]
    d = receive(sample, arm, (0, 6, 11))
    require_pair(d, levels=Free.levels)
    codes = d["codes"]
    predicted = {}
    if group == "induction":
        blocked, report, home = first_limit(d["log"], codes, d["lab"][:, :, :3])
        predicted["limit"] = blocked
    [(t, h)] = np.argwhere(d["hands"] > 0)
    if group == "induction":
        predicted["predicted"] = bool((report, home) == (t, h))
    # Strict contact read by the two homes in opposite orders.
    [(u, a, i)] = np.argwhere((codes // 27 == 2) & (codes // 9 % 3 == 0))
    [(v, b, j)] = np.argwhere((codes // 27 == 0) & (codes // 9 % 3 == 2))
    require(
        u == v == len(codes) - 1 and d["lab"][v, b, j] == a and d["lab"][u, a, i] == b,
        "terminal meeting",
    )
    return dict(
        reports=int(u + 1),
        at=int(t),
        home=int(h),
        end=int(a),
        target=bool(t == u and h == a),
        early=bool(t < u),
        other=bool(t == u and h == b),
        **predicted,
    )


def route(sample, arm):
    d = law.receive(sample, arm, (0, 6, 16))
    require_pair(d)
    m = Mesh(d["log"])
    e = m.ends.tolist().index([0, 6])
    g = d["gains"]
    require(
        g.shape == (7, 30) and np.array_equal(g[:, e], [-1, 1, -1, 1, -1, 1, -1]), "unexpected route"
    )
    series = d["series"]
    z = (series["lo"] - series["hi"]) / np.sqrt(12)
    link = np.stack([ports.pulse(i, x) for i, x in zip(setup(d["log"])[-1], z[0], strict=True)])
    E = np.zeros_like(link)
    q = law.Work.charges[arm]
    p = []
    for t in range(7):
        s = (-1) ** t
        require(s * z[t, e] < 0, "bad polarity")
        link, E = m.step(link, E, g[t])
        c = float(central(E)[e])
        j = -q if t % 2 else 0
        delta = -s * q * (c + j) + q * q / 2
        p.append([float(np.cos(delta / 6) ** 2), float(np.cos(c / 6) ** 2)])
    [(hit, which)] = np.argwhere(d["hands"] > 0)
    lost = int(hit) + int(hit == 6 and which == 6)
    require(which == (6 if lost % 2 else 0), "wrong detector")
    return dict(crossings=lost, forecast=p)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def one(job):
    root, folder, experiment, group, level, arm, start, n = job
    path = folder / f"{experiment}-{group}-{arm}-{start}.zip"
    cfg = Shuttle(0, "ordinary") if experiment == "route" else Free()
    rows = []
    impl = dict(work=law, crossing=crossing, induction=induction)[group]
    with induction.collider(root) as forward, zipfile.ZipFile(path, "x", zipfile.ZIP_DEFLATED) as z:
        for i in range(start, start + n):
            raw = pack(impl.settle(level, i, arm, forward, cfg))
            require(raw == pack(impl.settle(level, i, arm, fixture=cfg)), "replay")
            z.writestr(f"{i}.npz", raw)
            rows.append(
                route(restore(raw), arm) if experiment == "route" else score(restore(raw), group, arm)
            )
    return path.name, digest(path), rows


def run(root, folder, workers):
    folder.mkdir(exist_ok=False)
    plan = dict(
        kernel=induction.KERNEL,
        law="Unison Work",
        status="The final law remains open.",
        numpy=np.__version__,
    )
    jobs = [
        (root, folder, "route", "work", 0, arm, 29800000 + j, 64)
        for arm in ("minus", "plus")
        for j in range(0, 512, 64)
    ]
    for level, start, n in [(0, 29801000, 256), (1, 29802000, 64)]:
        for k in range(0, n, 16):
            for group, arm in [
                ("work", "minus"),
                ("work", "plus"),
                ("work", "neutral"),
                ("crossing", "minus"),
                ("induction", "minus"),
            ]:
                jobs.append((root, folder, "free" + str(level), group, level, arm, start + k, 16))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        out = list(pool.map(one, jobs))
    plan["files"] = {a: b for a, b, c in out}
    groups = {}
    for name, pin, rows in out:
        groups.setdefault(name.rsplit("-", 1)[0], []).extend(rows)
    results = {}
    for name, rows in groups.items():
        if name.startswith("route"):
            results[name] = score_transfers(rows)
            results[name]["omit_register"] = results[name].pop("frozen")
            continue
        moving = [r for r in rows if r["end"] != 0]
        results[name] = dict(
            n=len(rows),
            target=sum(r["target"] for r in rows),
            ahead=sum(r["early"] for r in rows),
            opposite=sum(r["other"] for r in rows),
            different=len(moving),
            different_target=sum(r["target"] for r in moving),
        )
        if "induction" in name:
            results[name].update(
                blocked=sum(r["limit"] for r in rows),
                predicted=sum(r["predicted"] for r in rows),
            )
    plan["results"] = results
    (folder / "manifest.json").write_text(
        json.dumps(plan, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    return results


if __name__ == "__main__":
    print("Unison Work, with Crossing and Induction controls. The final law remains open.")
    print(json.dumps(run(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])), indent=2))
