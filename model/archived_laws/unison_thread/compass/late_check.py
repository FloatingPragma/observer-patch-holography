"""Recheck both late deliveries using home divergences and Poisson-mixture tails."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.special import gammainc, gammaincc, gammaln, xlogy

from ...chime import sphere
from ...unison_weave.continuity import endpoints
from .. import law, run
from . import archive

TAIL = 0.00025


def _close(a, b):
    np.testing.assert_allclose(a, b, rtol=1.0e-9, atol=1.0e-8)


def _tails(stat, df, mu):
    """For noncentrality 2 mu, mix central chi-squares with a Poisson(mu) index."""
    width = 80 + 14 * np.sqrt(mu + 1)
    low = max(0, int(mu - width))
    high = int(mu + width) + 1
    missing = (gammaincc(low, mu) if low else 0.0) + gammainc(high + 1, mu)
    if missing > 1e-15:
        raise ArithmeticError("insufficient Poisson truncation")
    k = np.arange(low, high + 1)
    weight = np.exp(xlogy(k, mu) - gammaln(k + 1) - mu)
    weight /= weight.sum()
    shape = df / 2 + k
    return weight @ gammainc(shape, stat / 2), weight @ gammaincc(shape, stat / 2)


def _interval(item, power, df, n):
    stat = power / 3
    _close(
        [item["df"], item["statistic"], item["mean"]], [df, stat, (stat - df) / (4 * n)]
    )
    for name, tail in (("lower", 1), ("upper", 0)):
        cost = item[name]
        p = _tails(stat, df, 2 * n * cost)[tail]
        if cost > 0:
            np.testing.assert_allclose(p, TAIL, atol=1e-10, rtol=0)
        elif cost != 0 or (p < TAIL if tail else p > TAIL):
            raise ArithmeticError("incorrect clipping at zero")


def _verify(info, tape, path, ref):
    # Native home slots specify the two signed copies of each edge.
    slots, signs = endpoints(info)
    n = len(slots)
    d = csr_matrix(
        (signs.ravel(), (np.repeat(np.arange(n), 3), slots.ravel())),
        shape=(n, tape["lo"].shape[1]),
        dtype=float,
    )
    lam, vec = np.linalg.eigh((d @ d.T).toarray())
    _close(lam[:4], [0, *([lam[1]] * 3)])
    if not lam[4] > lam[1] > 1e-6:
        raise ArithmeticError("dipole not isolated")
    v = vec[:, 1:4] / np.sqrt(lam[1:4])
    degree = np.sqrt(0.25 + 2 * lam[4] / lam[1]) - 0.5
    # Opening 23 sees the load from close 22. Derive it from the
    # incoming digit rather than reading the preceding final digit.
    initial = np.asarray(info["initial_loads"])
    loads = sphere._codes(info)[:, 3 * 22 :: 3].T.astype(int) // 27
    x = (loads - initial) @ v
    avg = (tape["lo"][22:] + tape["hi"][22:]) / 2
    y = (d @ avg.T).T @ v
    rest = (avg**2).sum(1) - (y**2).sum(1)
    # A repeated eigenvalue can rotate the three columns. Align with the
    # exported transaction predictors only, checking the meters out of fit.
    with np.load(path) as src:
        left, _, right = np.linalg.svd(x.T @ src["signal"])
        rotation = left @ right
        _close(x @ rotation, src["signal"])
        _close(y @ rotation, src["meters"])
        _close(rest, src["other"])
    m = len(x)
    if (ref["first"], ref["last"]) != (22, 21 + m):
        raise ValueError("wrong window")
    power = (x * x).sum(1)
    order = np.argsort(power, kind="stable")
    size = m // 4
    for key, subset in (("low", order[:size]), ("high", order[-size:])):
        block = ref[key]
        np.testing.assert_array_equal(np.sort(block["labels"]), np.sort(22 + subset))
        _close([block["n"], block["predicted"]], [size, power[subset].mean() / 12])
        _interval(block["measured"], (y[subset] ** 2).sum(), 3 * size, size)
        _interval(
            block["complement"], rest[subset].sum(), size * (avg.shape[1] - 3), size
        )
    _interval(ref["varying"], ((y - y.mean(0)) ** 2).sum(), 3 * (m - 1), m)
    unit = ((y - x) ** 2).sum() / 3
    check = ref["unit_check"]
    _close(
        [check["value"], check["df"], check["tail"]],
        [unit, 3 * m, min(_tails(unit, 3 * m, 0))],
    )
    low, high = ref["low"], ref["high"]
    gap = high["measured"]["lower"] - low["measured"]["upper"]
    penalty = 1.25 * low["complement"]["upper"]
    exponent = 2 * (degree - 1)
    limit = (
        min(1.0, (max(0.0, gap) / penalty) ** (1 / exponent))
        if penalty
        else float(gap > 0)
    )
    _close(
        [
            ref[k]
            for k in (
                "predicted_gap",
                "lower",
                "upper",
                "penalty",
                "exponent",
                "positive_below",
            )
        ],
        [
            high["predicted"] - low["predicted"],
            gap,
            high["measured"]["upper"] - low["measured"]["lower"],
            penalty,
            exponent,
            limit,
        ],
    )


def verify(root):
    root = Path(root)
    if archive.digest(root / "manifest.json") != archive.digest(
        archive.ROOT / "manifest.json"
    ):
        raise ValueError("wrong manifest")
    view = archive.HERE / "late_view"
    saved = json.loads((archive.HERE / "late.json").read_bytes())
    meta = json.loads((view / "hashes.json").read_bytes())
    if (
        saved["archive"] != archive.digest(view / "hashes.json")
        or saved["tail"] != TAIL
        or meta["plan"] != archive.digest(archive.HERE / "LATE_PLAN.md")
        or meta["view"] != archive.digest(archive.ROOT / "hashes.json")
    ):
        raise ValueError("different extraction or plan")
    starts = {k: v for k, v in archive.cases().items() if k.startswith("L3-")}
    if list(starts) != list(saved["starts"]):
        raise ValueError("wrong starts")
    for key, case in starts.items():
        full = root / key
        path = view / (key + ".npz")
        if (
            case["files"]
            != {name: archive.digest(full / name) for name in run.booking.FILES}
            or archive.digest(path) != meta["reports"][path.name]
        ):
            raise ValueError("changed reports")
        log = json.loads((full / "home.json").read_bytes())
        with np.load(full / "pass.npz") as a, np.load(full / "versions.npz") as b:
            tape, book = dict(a), dict(b)
        law.audit(log, tape, book)
        for home, expected in zip((0, 1279), case["seals"], strict=True):
            info, meters, _, seal = law.deliver(log, tape, book, home)
            if (
                "seed" in info
                or seal != expected
                or home != seal["receiver"]
                or info["passes"] != case["writes"]
            ):
                raise ValueError("different receiver")
            _verify(info, meters, path, saved["starts"][key])
            print(key, home, "verified", flush=True)
            del info, meters
        del tape, book


if __name__ == "__main__":
    verify(sys.argv[1])
