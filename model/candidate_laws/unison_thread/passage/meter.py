"""Measure the electrical response of exactly the clocks selected for passage."""

import json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.stats import chi2
from ...unison_shuttle.cycles.paths import arrangements
from . import read, settle

HERE = settle.HERE


def design(info, tape, rows):
    mesh, _, _, a, _, x = arrangements(info, tape["lab"])
    all_gains = x.astype(int) - a.astype(int)
    tagged = np.zeros((*x.shape, 3), float)
    tagged[:, :, 2] = all_gains
    for row in rows:
        k = (row["q"] + 1) // 2
        steps = 0
        for t, e, i, j, _, _, c, _ in row["events"]:
            u, v, w = (c // m % 3 for m in (27, 9, 3))
            if abs(u - v) == 2:
                break
            if u == w:
                continue
            if v != 1 or u != 1 + row["q"] or w != 1:
                raise ValueError("unidentified move")
            index = t - 1, e
            gain = (w - u) * (1 if i < j else -1)
            if tagged[index][2] != gain:
                raise ValueError("duplicate or reversed move")
            tagged[index][k] = gain
            tagged[index][2] = 0
            steps += 1
        if steps != row["hops"]:
            raise ValueError("incomplete track")
    if not np.array_equal(tagged.sum(2), all_gains):
        raise ValueError("unmatched current")
    return mesh.pair, tagged[:-1]


def stats(info, tape, rows):
    pair, currents = design(info, tape, rows)
    t, e, _ = currents.shape
    # Fix one redundant home potential to zero, only its edge differences matter.
    d = coo_matrix(
        (np.tile([1.0, -1.0], e), (pair.ravel(), np.repeat(np.arange(e), 2))),
        shape=(len(info["faces"]), e),
    ).tocsr()[:-1]
    y = (tape["lo"][1:] + tape["hi"][1:]) / 2
    z = np.concatenate((currents.cumsum(0), y[:, :, None]), axis=2)
    z -= z.mean(axis=0)
    rhs = d @ z.transpose(1, 0, 2).reshape(e, -1)
    potentials = splu((d @ d.T).tocsc()).solve(rhs)
    if np.max(abs(d @ (d.T @ potentials) - rhs)) > 1e-8:
        raise ArithmeticError("inaccurate projection")
    projected = (d.T @ potentials).reshape(e * t, 4)
    gram = projected.T @ projected
    return gram[:3, :3], gram[:3, 3], float(gram[3, 3])


def fit(blocks):
    a = sum(block[0] for block in blocks)
    b = sum(block[1] for block in blocks)
    c = sum(block[2] for block in blocks)
    modes = sum(block[3] for block in blocks)
    g = np.linalg.solve(a, b)
    v = 3 * np.linalg.inv(a)
    ans = {}
    for label, line in dict(
        vacancy=[1, 0, 0],
        double=[0, 1, 0],
        other=[0, 0, 1],
        sum=[1, 1, 0],
        difference=[1, -1, 0],
    ).items():
        value = float(line @ g)
        error = float(np.sqrt(line @ v @ line))
        ans[label] = dict(
            value=value, error=error, interval=[value - 5 * error, value + 5 * error]
        )

    def check(r, dof):
        s = float((c - 2 * b @ r + r @ a @ r) / 3)
        return dict(
            chi2=s, df=dof, two_sided=float(2 * min(chi2.cdf(s, dof), chi2.sf(s, dof)))
        )

    return dict(gains=ans, fitted=check(g, modes - 3), unit=check(np.ones(3), modes))


def report():
    from . import meter_check

    out = {}
    for level in ("L3", "L2"):
        cases = [k for k in settle.cases(settle.ROOT) if k.startswith(level)]
        tests = {}
        for key in ("all", "unambiguous"):
            blocks, counts = [], {}
            err = 0.0
            for k in cases:
                info, tape, _ = settle.read(k)
                rows = [
                    row
                    for row in read.select(info, tape["lab"])
                    if key == "all" or not row["ambiguous"]
                ]
                counts[k] = [sum(r["q"] == q for r in rows) for q in (-1, 1)]
                stats0 = stats(info, tape, rows)
                independent = meter_check.stats(info, tape, rows)
                for m, w in zip(stats0, independent, strict=True):
                    np.testing.assert_allclose(m, w, atol=1e-7, rtol=1e-9)
                    err = max(err, float(np.max(np.abs(m - w))))
                n = (info["passes"] - 2) * (len(info["faces"]) - 1)
                blocks.append((*stats0, n))
            tests[key] = dict(**fit(blocks), counts=counts, max_error=err)
        out[level] = tests
    return dict(
        manifest=settle.digest(settle.ROOT / "manifest.json"),
        plan=settle.digest(HERE / "CURRENT_PLAN.md"),
        panels=out,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
