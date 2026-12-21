"""Predict the terminal home and the signed excesses from delivered contacts."""

import sys
import json
import zipfile
from pathlib import Path
from hashlib import sha256
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from ..unison_induction.release import pack, restore
from ..unison_induction.isolated import Pair
from ..unison import observer
from .law import settle, receive
from ..unison_induction.law import collider, KERNEL
from ..unison_induction.records import require, require_pair
from ..unison_induction.slot import CHARGE


class Opening(Pair):
    levels = (0, 1, 2)


def predict(codes, visits, q):
    # Independent outward counts from double -> single contacts across
    # each link. A second traversal in one direction triggers excess.
    require(visits.shape == codes.shape, "visit count")
    mask = (codes // 27 == 2) & (codes // 9 % 3 == 1) & (codes // 3 % 3 == 1)
    [(t, h, s)] = np.argwhere((codes // 27 == 2) & (codes // 9 % 3 == 0))
    stamp = np.zeros_like(visits)
    current = {}
    for step, source, slot in np.argwhere(mask):
        target = visits[step, source, slot]
        k = tuple(sorted((source, target)))
        orient = 1 if source < target else -1
        value = current.get(k, 0) - orient * q
        if abs(value) == 2:
            amount = 3 * value // 2
            j = visits[step, target].tolist().index(source)
            stamp[step, source, slot] = orient * amount
            stamp[step, target, j] = -orient * amount
            value -= amount
        current[k] = value
    return (t, h), stamp


def read(sample, arm):
    d = receive(sample, arm, (0, 6, 11))
    require_pair(d, levels=Opening.levels)
    (t, h), carry = predict(d["codes"], d["lab"][:, :, :3], CHARGE[arm])
    require(np.array_equal(d["lab"][:, :, 6:], carry), "bad excess")
    require(np.argwhere(d["hands"] > 0).tolist() == [[t, h]], "bad destination")
    ps = list(observer.packets(*sample))

    def cut(i):
        p = ps[i]
        change = int(p["codes"][t * 3 + 2] // 3 % 3) - p["opening"]
        return float(np.where(np.asarray(p["neighbors"]) > i, 1, -1) @ p["close"][t] - change)

    return dict(
        reports=int(t + 1),
        target=int(h),
        carry=int(np.count_nonzero(carry) // 2),
        source=-cut(0),
        arrival=cut(h),
    )


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def one(job):
    ld, out, level, start, n, arm = job
    path = out / f"{level}-{start}-{arm}.zip"
    rows = []
    with collider(ld) as forward, zipfile.ZipFile(path, "x", zipfile.ZIP_DEFLATED) as z:
        for i in range(start, start + n):
            raw = pack(settle(level, i, arm, forward, Opening()))
            require(raw == pack(settle(level, i, arm, fixture=Opening())), "replay")
            z.writestr(f"{i}.npz", raw)
            rows.append(read(restore(raw), arm))
    return path.name, digest(path), rows


def run(ld, folder, workers):
    folder.mkdir(exist_ok=False)
    plan = dict(
        kernel=KERNEL, numpy=np.__version__, law="Unison Carry", status="The final law remains open."
    )
    jobs = []
    for level, start, n in [
        (0, 29801000, 256),
        (1, 29802000, 64),
        (0, 29900000, 128),
        (1, 29901000, 64),
        (2, 29902000, 8),
    ]:
        k = [32, 8, 1][level]
        for j in range(0, n, k):
            for arm in (("minus",) if level == 2 or start < 29900000 else ("minus", "plus")):
                jobs.append((ld, folder, level, start + j, k, arm))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        info = list(pool.map(one, jobs))
    plan["files"] = {a: b for a, b, c in info}
    sets = {}
    for task, (_, _, rows) in zip(jobs, info, strict=True):
        _, _, level, first, n, arm = task
        name = "control" if first < 29900000 else "fresh"
        sets.setdefault(f"{name}-{level}-{arm}", []).extend(rows)
    for sign in ("minus", "plus"):
        sets[sign] = [
            r for k, v in sets.items() if k.startswith("fresh-") and k.endswith(sign) for r in v
        ]
    plan["results"] = {name: describe(rows) for name, rows in sets.items()}
    (folder / "manifest.json").write_text(
        json.dumps(plan, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    return plan["results"]


def describe(rows):
    moving = [r for r in rows if r["target"] != 0]
    return dict(
        n=len(rows),
        different=len(moving),
        carry=sum(r["carry"] > 0 for r in rows),
        total=sum(r["carry"] for r in rows),
        longest=max(r["reports"] for r in rows),
        max_carries=max(r["carry"] for r in rows),
        source=float(np.mean([r["source"] for r in moving])),
        arrival=float(np.mean([r["arrival"] for r in moving])),
        half=12 / len(moving) ** 0.5,
    )


if __name__ == "__main__":
    print("Unison Carry. The final law remains open.")
    print(json.dumps(run(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])), indent=2))
