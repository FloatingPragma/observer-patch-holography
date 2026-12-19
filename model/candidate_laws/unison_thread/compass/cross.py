"""Isolate the mixed vacancy and double contribution to the dipole cost."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy.stats import chi2

from . import archive, diamond, late
from .. import run
from ..radial import project, sky

ROOT = archive.HERE / "cross_view"
PANELS = ("phase", "confirm")


def earlier(panel):
    return json.loads((project.HERE / "observed" / (panel + "_sky.json")).read_bytes())


def capture(root, dest):
    dest.mkdir(parents=True, exist_ok=False)
    exports = {}
    for src in (run.HERE / "phase", root):
        panel = src.name
        ref = earlier(panel)
        if archive.digest(src / "manifest.json") != ref["manifest"]:
            raise ValueError("different start")
        for who in (0, 1279):
            info, tape, _, seals = run.receive(ref["key"], who, src)
            keep, q, words = sky.source(info)
            path = sky.follow(words, tape["lab"], int(keep[0]), q.argmin(1))
            if (
                run.sha256(path.tobytes()).hexdigest() != ref["path"]
                or seals != ref["seals"]
            ):
                raise ValueError("different path or seal")
            frame = project.frame(info, check=bool(who))
            v, lam, pairs = frame[:3]
            v = v[:, :3] / np.sqrt(lam[:3])
            a, b = pairs.T
            y = (tape["lo"][keep + 1] + tape["hi"][keep + 1]) / 2
            if not who:
                basis = v
                left = np.minimum(q, 0) @ v
                right = np.maximum(q, 0) @ v
                z = y @ (v[a] - v[b])
                start = int(keep[0] + 1)
            else:
                div = np.stack(
                    [
                        np.bincount(a, h, minlength=len(v))
                        - np.bincount(b, h, minlength=len(v))
                        for h in y
                    ]
                )
                change = np.linalg.lstsq(v, basis, rcond=None)[0]
                np.testing.assert_allclose(v @ change, basis, atol=1e-9, rtol=0)
                for expected, m in (
                    (left, np.minimum(q, 0)),
                    (right, np.maximum(q, 0)),
                    (z, div),
                ):
                    np.testing.assert_allclose(
                        m @ v @ change, expected, atol=1e-8, rtol=0
                    )
            del tape, info, words, y
        packet = dest / (panel + ".npz")
        np.savez_compressed(packet, vacancy=left, doubles=right, meters=z, first=start)
        exports[panel] = dict(
            file=archive.digest(packet), path=ref["path"], manifest=ref["manifest"]
        )
        print("verified", panel, flush=True)
    (dest / "hashes.json").write_text(json.dumps(exports, indent=1) + "\n")


def weights(x, y):
    # Centring only changes terms already projected off.
    u, v = diamond.centered(x), diamond.centered(y)
    cols = [np.ones(len(x)), *u.T, *v.T]
    for z in (u, v):
        cols.extend(z[:, i] * z[:, j] for i in range(3) for j in range(i + 1))
    cols.extend(u[:, i] * v[:, j] for i in range(3) for j in range(3) if i != j)
    p = u * v
    cols.extend([p[:, i] - p[:, 2] for i in range(2)])
    nuisance = np.column_stack(cols)
    h = p.sum(1)
    coeff, _, rank, _ = np.linalg.lstsq(nuisance, h, rcond=None)
    r = h - nuisance @ coeff
    half = np.maximum(r, 0.0).sum()
    if half < 1e-8:
        raise ValueError("no cross contrast")
    w = r / half
    alpha = float((r @ r) / (3 * half))
    a = np.column_stack([np.ones(len(x)), x, y])
    check = np.zeros((7, 7))
    check[1:4, 4:] = check[4:, 1:4] = np.eye(3) * alpha
    err = float(abs(a.T @ (w[:, None] * a) - check).max())
    if err > 1e-9:
        raise ArithmeticError("unresolved contrast")
    return w, dict(alpha=alpha, residual_error=err, nuisance_rank=int(rank))


def estimate(x, y, z):
    w, measure = weights(x, y)
    design = np.column_stack([diamond.centered(x), diamond.centered(y)])
    obs = diamond.centered(z)
    g, _, rank, s = np.linalg.lstsq(design, obs, rcond=None)
    if rank != 6:
        raise ValueError("unidentified maps")
    a, b = np.split(g, 2)
    cov = 3 * np.linalg.inv(design.T @ design)
    plus = np.hstack([np.eye(3), np.eye(3)])
    minus = np.hstack([np.eye(3), -np.eye(3)])
    se = float(np.sqrt(np.trace(plus @ cov @ plus.T)))
    trace = float(np.trace(a + b))
    sum_floor = max(0.0, abs(trace) - 5 * se) ** 2 / 3
    diff = minus @ cov @ minus.T
    white = np.linalg.solve(np.linalg.cholesky(diff), a - b)
    v = float(np.sum(white**2))
    upper = late.interval(3 * v, 9, 1)["upper"] * 4
    diff_max = float(upper * np.linalg.eigvalsh(diff)[-1])
    floor = (sum_floor - diff_max) / 4
    residual = float(np.sum((obs - design @ g) ** 2) / 3)
    # Retrospective direct square without either fitted matrix. Centring
    # introduces common noise, hence both projections in the variance.
    direct = float(w @ np.sum(obs**2, axis=1) / 12)
    direction = diamond.centered(w[:, None] * diamond.centered(x + y))
    variance = 54 * (w @ w) * (1 - 2 / len(w)) + 12 * np.sum(direction**2)
    df = 3 * (len(x) - 7)
    return dict(
        n=len(x),
        **measure,
        positive=int((w > 0).sum()),
        condition=float(s[0] / s[-1]),
        direct=direct,
        unit_sd=float(np.sqrt(variance) / 12),
        trace_sum=trace,
        se=se,
        sum_squared_lower=sum_floor,
        difference_stat=v,
        difference_upper=upper,
        diff_squared_upper=diff_max,
        product=float((a * b).sum()),
        product_lower=floor,
        predicted=measure["alpha"] / 2,
        cost_lower=measure["alpha"] * floor / 6,
        residual=dict(
            df=df,
            value=residual,
            tail=float(min(chi2.cdf(residual, df), chi2.sf(residual, df))),
        ),
    )


def report(root=ROOT):
    path = root / "hashes.json"
    links = json.loads(path.read_bytes())
    result = {}
    for name in PANELS:
        file = root / (name + ".npz")
        link = links[name]
        ref = earlier(name)
        if archive.digest(file) != link["file"] or any(
            ref[k] != link[k] for k in ("path", "manifest")
        ):
            raise ValueError("changed records")
        with np.load(file) as src:
            result[name] = dict(
                first=int(src["first"]),
                **estimate(src["vacancy"], src["doubles"], src["meters"]),
            )
    return dict(
        plan=archive.digest(archive.HERE / "CROSS_PLAN.md"),
        records=archive.digest(path),
        starts=result,
    )


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "export":
        capture(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        print(json.dumps(report(), indent=1, allow_nan=False))
