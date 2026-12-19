"""Later dipole power from both complete receiver deliveries of the L3 starts."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2, ncx2

from . import archive, diamond
from .. import law, run
from ..radial import project

HERE = archive.HERE
ROOT = HERE / "late_view"
TAIL = 0.00025
FIRST = 22


def deliveries(key, root):
    row = archive.cases()[key]
    dest = root / key
    if row["files"] != {f: archive.digest(dest / f) for f in run.booking.FILES}:
        raise ValueError("changed full booking")
    log = json.loads((dest / "home.json").read_bytes())
    with np.load(dest / "pass.npz") as src, np.load(dest / "versions.npz") as versions:
        tape, book = dict(src), dict(versions)
    if key != f"L{log['level']}-{log['seed']}" or log["passes"] != row["writes"]:
        raise ValueError("different start")
    law.audit(log, tape, book)
    for home, expected in zip((0, 1279), row["seals"], strict=True):
        info, meters, _, seal = law.deliver(log, tape, book, home)
        if "seed" in info or seal != expected or seal["receiver"] != home:
            raise ValueError("wrong receiver")
        yield info, meters


def extract(info, tape, frame, other):
    if any(info[k] != other[k] for k in ("faces", "neighbors", "initial_loads")):
        raise ValueError("wrong sphere")
    x, g = diamond.band(info, frame)
    y = (tape["lo"][FIRST:] + tape["hi"][FIRST:]) / 2
    z = y @ g
    rest = np.sum((y - z @ g.T) ** 2, axis=1)
    if not np.allclose(
        np.sum(y * y, axis=1), rest + np.sum(z * z, axis=1), rtol=0, atol=1e-7
    ):
        raise ArithmeticError("residual power")
    return dict(signal=x[FIRST - 1 :], meters=z, other=rest)


def export(root, dest):
    dest.mkdir(parents=True, exist_ok=False)
    for key in archive.cases():
        if not key.startswith("L3"):
            continue
        head, _ = archive.inputs(key)
        frame = project.frame(head)
        packets = [
            extract(info, tape, frame, head) for info, tape in deliveries(key, root)
        ]
        for k in packets[0]:
            np.testing.assert_array_equal(packets[0][k], packets[1][k], strict=True)
        np.savez_compressed(dest / (key + ".npz"), **packets[0])
        print("verified", key, flush=True)
    links = {p.name: archive.digest(p) for p in sorted(dest.glob("*.npz"))}
    meta = dict(
        view=archive.digest(archive.ROOT / "hashes.json"),
        plan=archive.digest(HERE / "LATE_PLAN.md"),
        reports=links,
    )
    (dest / "hashes.json").write_text(json.dumps(meta, indent=1) + "\n")


def interval(power, df, n, tail=TAIL):
    """Two one-sided endpoints for mean cost. Project edge cases to zero."""
    v = float(power / 3)

    def invert(func, direction):
        def difference(a):
            return direction * (func(v, df, a) - tail)

        if difference(0.0) >= 0:
            return 0.0
        b = v + df + 100.0
        while difference(b) < 0:
            b *= 2
        return float(brentq(difference, 0.0, b) / (4 * n))

    return dict(
        df=df,
        statistic=v,
        mean=(v - df) / (4 * n),
        lower=invert(ncx2.sf, 1),
        upper=invert(ncx2.cdf, -1),
    )


def cost(xt, yt, rest, order, edges):
    n = len(order)
    return dict(
        n=n,
        labels=(order + FIRST).tolist(),
        predicted=float(np.sum(xt[order] ** 2) / (12 * n)),
        measured=interval(np.sum(yt[order] ** 2), 3 * n, n),
        complement=interval(rest[order].sum(), (edges - 3) * n, n),
    )


def assess(x, y, rest, edges, nu):
    if (
        x.shape != y.shape
        or x.shape != (len(rest), 3)
        or np.min(rest) < 0
        or not nu > 1
    ):
        raise ValueError("inconsistent readings")
    order = np.argsort(np.sum(x * x, axis=1), kind="stable")
    n = len(order) // 4
    lo = cost(x, y, rest, order[:n], edges)
    hi = cost(x, y, rest, order[-n:], edges)
    gap = hi["measured"]["lower"] - lo["measured"]["upper"]
    worst = 1.25 * lo["complement"]["upper"]
    end = (
        min(1.0, (max(0, gap) / worst) ** (1 / (2 * nu - 2)))
        if worst
        else float(gap > 0)
    )
    stat = float(np.sum((y - x) ** 2) / 3)
    df = int(y.size)
    return dict(
        first=FIRST,
        last=FIRST + len(x) - 1,
        low=lo,
        high=hi,
        predicted_gap=hi["predicted"] - lo["predicted"],
        lower=gap,
        upper=hi["measured"]["upper"] - lo["measured"]["lower"],
        exponent=2 * nu - 2,
        penalty=worst,
        positive_below=end,
        varying=interval(np.sum(diamond.centered(y) ** 2), df - 3, len(y)),
        unit_check=dict(
            value=stat, df=df, tail=float(min(chi2.cdf(stat, df), chi2.sf(stat, df)))
        ),
    )


def report(root=ROOT):
    path = root / "hashes.json"
    meta = json.loads(path.read_bytes())
    names = [k for k in archive.cases() if k.startswith("L3")]
    if (
        meta["view"] != archive.digest(archive.ROOT / "hashes.json")
        or meta["plan"] != archive.digest(HERE / "LATE_PLAN.md")
        or list(meta["reports"]) != [k + ".npz" for k in names]
    ):
        raise ValueError("wrong plan or sample")
    result = {}
    for key in names:
        info, tape = archive.inputs(key)
        nu = float(project.frame(info)[6][1])
        src = root / (key + ".npz")
        if archive.digest(src) != meta["reports"][src.name]:
            raise ValueError("wrong late report")
        with np.load(src) as data:
            if len(data["other"]) != archive.cases()[key]["writes"] - FIRST:
                raise ValueError("wrong number of closes")
            result[key] = assess(
                data["signal"], data["meters"], data["other"], tape["lo"].shape[1], nu
            )
    return dict(archive=archive.digest(path), tail=TAIL, starts=result)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "export":
        export(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        print(json.dumps(report(), indent=1, allow_nan=False))
