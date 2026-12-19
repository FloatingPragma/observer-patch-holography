"""Whole closed charge groups from sealed comparison words, including like meetings."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np

from .. import records
from ..cycles import paths, prices
from ..repeat.read import ROOT as NEW
from ..quiet.read import ROOT as OLD

HERE = Path(__file__).parent
PANELS = {"quiet": OLD, "repeat": NEW}
PINS = {
    "quiet": "29d3bfdc11fa1de0e9c97343b57899851428d9b0a731b8cc04f033958bfcee9b",
    "repeat": "d6c008d7a9ad4bdb108312bb9aa0ecf3d83973d9c9ceca20848bc6f769b3270d",
}


def group(info, tape):
    mesh, left, right, u, v, x = paths.arrangements(info, tape["lab"])
    a, b = mesh.pair.T
    f = x - u
    opened = np.array(info["initial_loads"]) - 1
    names = np.arange(mesh.n)
    live = np.where(opened != 0, names, -1)
    owner = np.full_like(f, -1)
    losses = np.zeros(mesh.n, int)
    root = names.copy()
    for t in range(len(f)):
        progress = np.zeros(mesh.n, int)
        relevant = (f[t] != 0) | ((u[t] != 1) & (v[t] != 1))
        while progress.min() < 3:
            ready = (progress[a] == left[t]) & (progress[b] == right[t])
            if not ready.any():
                raise ValueError("appointment cycle")
            for e in np.flatnonzero(ready & relevant):
                i, j = a[e], b[e]
                p, q = live[i], live[j]
                if p >= 0 and q >= 0:
                    # The choice of labels at a like meeting is immaterial.
                    lo, hi = sorted((root[p], root[q]))
                    if lo != hi:
                        root[root == hi] = lo
                    if f[t, e]:
                        assert opened[p] == -opened[q]
                        owner[t, e] = p
                        losses[p] += 1
                        live[i] = live[j] = -1
                    else:
                        assert opened[p] == opened[q]
                else:
                    assert (p >= 0) != (q >= 0) and f[t, e]
                    owner[t, e] = max(p, q)
                    live[i], live[j] = q, p
            progress[a[ready]] += 1
            progress[b[ready]] += 1
    survivors = live[live >= 0]
    np.testing.assert_array_equal(
        np.where(live >= 0, opened[live], 0), np.array(info["final_loads"]) - 1
    )
    assert losses.sum() == info["strict_repairs"]
    np.testing.assert_array_equal(owner >= 0, f != 0)
    components = []
    bucket = np.zeros(mesh.n, int)
    moves = np.bincount(root[owner[owner >= 0]], minlength=mesh.n)
    for r in np.unique(root[opened != 0]):
        initial = names[root == r]
        k = int(losses[initial].sum())
        n = int((root[survivors] == r).sum())
        m = int(moves[r])
        assert len(initial) == 2 * k + n and m >= k
        if not n:
            assert k > 0 and opened[initial].sum() == 0
            bucket[r] = 1 if m == k else 2
        components.append(dict(initial=initial.tolist(), pairs=k, survivors=n, moves=m))
    cls = np.where(owner >= 0, bucket[root[owner]], 0)
    return mesh, f, cls, components


def price(B, f, y, Z, w, constant):
    # Form the signed contrast before the solve to include all covariance terms.
    q = prices.suffix(w)
    c = -(B.T @ q.T).T
    loop = prices.reading(
        constant + prices.dot(f, q) + prices.dot(Z, c), prices.LOOP_VAR * prices.sq(c)
    )
    op = prices.reading(constant + prices.dot(w, y), 3 * prices.sq(w))
    diff = prices.reading(op["value"] - loop["value"], op["se"] ** 2 + loop["se"] ** 2)
    return dict(
        opening=op,
        loop=loop,
        joint=prices.combine(B, y, Z, f, w, constant),
        difference=diff,
    )


def case(args):
    root, key, pin, seals = args
    info, tape, _, got = records.receive(root, key, pin)
    if got != seals:
        raise ValueError("seal mismatch")
    mesh, f, cls, groups = group(info, tape)
    fast, slow = [
        sum(
            g["pairs"]
            for g in groups
            if not g["survivors"] and (g["moves"] == g["pairs"]) == same
        )
        for same in (True, False)
    ]
    row = dict(groups=groups, fast=fast, slow=slow)
    if not (fast and slow):
        return row
    F = f * ((cls == 2) / slow - (cls == 1) / fast)
    y, Z = prices.instruments(tape)
    B = prices.kick_matrix(mesh)
    lag = np.zeros_like(F)
    lag[:-1] = F[1:]
    row["first"] = price(B, f, y, Z, lag / 6, prices.dot(F, f) / 12)
    row["mid"] = price(B, f, y, Z, (F + lag) / 12, 0.0)
    _, U = prices.basis(B.shape, tuple(B.indices), tuple(B.indptr), tuple(B.data))
    pair = 2 * np.cumsum(f, axis=0) - f
    row["gauss"] = prices.dot(F, pair - (pair @ U) @ U.T) / 12
    return row


def summary(rows):
    keep = [r for r in rows if "first" in r]
    n = len(keep)
    out = dict(eligible=n, starts=len(rows))
    if not n:
        return out
    out["gauss"] = sum(r["gauss"] for r in keep) / n
    for k in ("fast", "slow"):
        out[k] = sum(r[k] for r in keep)
    for k in ("first", "mid"):
        out[k] = {}
        for method in keep[0][k]:
            items = [r[k][method] for r in keep]
            out[k][method] = prices.reading(
                sum(d["value"] for d in items) / n,
                sum(d["se"] ** 2 for d in items) / n**2,
            )
    return out


def run():
    cases, panels = {}, {}
    with ProcessPoolExecutor(max_workers=4) as pool:
        for title, root in PANELS.items():
            if records.booking.digest(root / "manifest.json") != PINS[title]:
                raise ValueError("wrong archive")
            pins = json.loads((root / "manifest.json").read_bytes())["cases"]
            seals = json.loads((root / "receipts.json").read_bytes())
            jobs = [(root, k, p, seals[k]) for k, p in pins.items()]
            rows = list(pool.map(case, jobs))
            for key, row in zip(pins, rows, strict=True):
                law, name, setup = key.split("/")
                assert name not in cases and law == "shuttle" and setup == "quiet"
                cases[name] = row
            panels[title] = summary(rows)
    return dict(
        plans=records.booking.digest(HERE / "PLAN.md"),
        manifests=PINS,
        cases=cases,
        panels=panels,
    )


if __name__ == "__main__":
    data = run()
    (HERE / "result.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
    print(data["panels"])
