"""Read a magnetic stiffness from the two lowest angular multiplets."""

from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json

import numpy as np
from scipy.linalg import eigh
from scipy.stats import chi2, norm

from . import impulse
from .sector import NOISE

HERE = impulse.HERE
ALPHA = 0.01 / (200 * 256)
Z = float(norm.isf(ALPHA))
VAR = float(NOISE[2, 2])
BINS = {"2-8": (2, 8), "9-24": (9, 24), "25-64": (25, 64), "65+": (65, None)}


@lru_cache(maxsize=2)
def chart(level):
    faces = impulse.source.sphere.sphere(level)
    m = faces.max() + 1
    edges = {
        tuple(sorted((a, b))) for row in faces for a, b in zip(row, np.roll(row, 1))
    }
    a, b = np.array(sorted(edges)).T
    C = np.zeros((len(a), m))
    C[np.arange(len(a)), a] = 1
    C[np.arange(len(a)), b] = -1
    M = abs(C).sum(0) / 6
    lam, V = eigh(C.T @ C, np.diag(M), subset_by_index=(0, 9))
    assert lam[9] > lam[8] + 1e-6 and lam[1] > 0
    first, second = lam[1:4].mean(), lam[4:9].mean()
    assert np.ptp(lam[1:4]) < 1e-9 and np.ptp(lam[4:9]) < 1e-9
    F = V[:, 1:9] * np.sqrt(M[:, None])
    np.testing.assert_allclose(F.T @ F, np.eye(8), atol=1e-11)
    L1, L2 = (F[:, :3] ** 2).mean(1), (F[:, 3:] ** 2).mean(1)
    w = (second * L2 - first * L1) / (second - first)
    np.testing.assert_allclose(w.sum(), 1, atol=1e-11)
    rows = (F[:, :, None] * F[:, None, :]).reshape(m, -1)
    eye = np.eye(8).ravel()
    A = rows - (rows @ eye)[:, None] * eye / 8
    basis, D, _ = np.linalg.svd(A, full_matrices=False)
    take = D > 1e-9
    assert (D[~take] < 1e-11).all()
    singular = np.linalg.svd(rows, compute_uv=False)
    rank = int((singular > 1e-9).sum())
    # Upper bound on rank by symmetry, independent of tiny singular values.
    radius = singular[0] * np.sqrt(VAR * chi2.isf(ALPHA, 36))
    cap = float(np.sum(np.abs(w)))
    meta = dict(
        first=float(first),
        second=float(second),
        r0=float(6 / np.sqrt(second - first)),
        weight_min=float(w.min()),
        cap=cap,
        rank=rank,
        shape=int(take.sum()),
        radius=float(radius),
        se=float(np.linalg.norm(w) * np.sqrt(VAR)),
    )
    return faces, F, w, basis[:, take], meta


def shape_test(r, basis, scale):
    df = len(r) * basis.shape[1]
    return float(((r @ basis) ** 2).sum() / scale), int(df)


def window(K, diff, blank, F, w, basis, meta):
    n = len(K)
    if not n:
        return dict(n=0)
    mean = K.mean(0)
    G = F.T @ (mean[:, None] * F)
    eigen = np.linalg.eigvalsh(G)
    Q, df = shape_test(K, basis, VAR)
    control, _ = shape_test(blank, basis, 3.0)
    cutoff = chi2.isf(ALPHA, df)
    return dict(
        n=n,
        B=float(mean @ w),
        se=meta["se"] / np.sqrt(n),
        minimum=float(eigen[0]),
        maximum=float(eigen[-1]),
        radius=meta["radius"] / np.sqrt(n),
        q=Q,
        df=df,
        cut=float(cutoff),
        blank=control,
        delta=float(diff.mean(0) @ w),
        err=float(np.linalg.norm(w) * np.sqrt(NOISE[3, 3] / n)),
    )


def compare(b, meta):
    # Use the exact detector variance of a single linear contrast.
    results = []
    s = meta["se"]
    for a in (1, 2):
        for c in range(4, min(9, len(b) + 1)):
            left, right = 3 - a, c - 3
            u = right / (left + right)
            m = float(u * b[a - 1] + (1 - u) * b[c - 1])
            r = u * u + (1 - u) ** 2

            def lower(scale):
                return float(b[2] - scale * m - Z * s * np.sqrt(1 + scale**2 * r))

            # Necessary bound on R^(-2) for the proposed sub-write extension.
            factor = np.exp(meta["cap"] * left * right / meta["r0"] ** 2)
            results.append(dict(a=a, c=c, m=m, flat=lower(1), curved=lower(factor)))
    return results


def compare_windows(early, late):
    if not early["n"] or not late["n"]:
        return None
    a, b = early["B"], late["B"]
    se = float(np.hypot(early["se"], late["se"]))
    d = dict(drop=a - b, sd=se)
    if min(a - Z * early["se"], b - Z * late["se"]) > 0:
        d.update(
            ratio=float(np.sqrt(a / b)),
            lo=float(np.sqrt((a - Z * early["se"]) / (b + Z * late["se"]))),
            hi=float(np.sqrt((a + Z * early["se"]) / (b - Z * late["se"]))),
        )
    return d


def read(info, tape):
    faces, F, w, basis, meta = chart(info["level"])
    np.testing.assert_array_equal(info["faces"], faces)
    rate = tape["rate"]
    k = rate[:, :, 0] * 2 / 15 + rate[:, :, 2] * 0.3
    diff = rate[:, :, 0] / 3 - rate[:, :, 2] / 2
    blank = (tape["lo"][1:, : len(w)] + tape["hi"][1:, : len(w)]) / 2 - tape["close"][
        :-1, : len(w)
    ]
    blank = np.vstack([np.zeros(len(w)), blank / np.sqrt(2)])
    out = {}
    for label, (i, j) in BINS.items():
        win = slice(i - 1, j)
        out[label] = window(k[win], diff[win], blank[win], F, w, basis, meta)
    first = k[:8] @ w
    return dict(
        first=first.tolist(),
        windows=out,
        contrast=compare(first, meta),
        growth=compare_windows(out["2-8"], out["65+"]),
    )


def one(job):
    pin, info, tape = impulse.source.extract(job)
    return job[1], pin, read(info, tape)


def summary(rows):
    windows = {}
    for label in BINS:
        panel = [r["windows"][label] for r in rows if r["windows"][label]["n"]]
        windows[label] = dict(
            n=len(panel),
            positive=sum(bool(r["minimum"] > r["radius"]) for r in panel),
            shape=sum(r["q"] > r["cut"] for r in panel),
            blank=sum(r["blank"] > r["cut"] for r in panel),
        )
    growth = [r["growth"] for r in rows if r["growth"] is not None]

    def reversal(r):
        a, b = r["windows"]["2-8"], r["windows"]["65+"]
        return bool(
            a["n"]
            and b["n"]
            and a["delta"] > Z * a["err"]
            and b["delta"] < -Z * b["err"]
        )

    return dict(
        n=len(rows),
        panel=windows,
        reversals=sum(map(reversal, rows)),
        through65=len(growth),
        drop=sum(bool(r["drop"] > Z * r["sd"]) for r in growth),
        ratio=sum(r.get("lo", 0) > 1 for r in growth),
        peak=[
            sum(
                any(t["a"] == a and t["curved"] > 0 for t in r["contrast"])
                for r in rows
            )
            for a in [1, 2]
        ],
    )


def run(data, extra, large):
    pins, entries = {}, {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for key, pin, row in pool.map(one, impulse.source.jobs(data, extra, large)):
            if key in entries:
                raise ValueError("duplicate booking")
            if pin is not None:
                pins[key] = pin, None
            entries[key] = row
            print(key, row["growth"], flush=True)
    impulse.source.replication.combine(pins, lambda z: len(z))
    if (
        entries.keys()
        != json.loads((HERE / "impulse.json").read_bytes())["cases"].keys()
    ):
        raise ValueError("missing history")
    return dict(
        z=Z,
        alpha=ALPHA,
        panels={
            f"L{j}": dict(
                chart=chart(j)[-1],
                **summary([r for k, r in entries.items() if k.startswith(f"L{j}")]),
            )
            for j in [2, 3]
        },
        cases=entries,
    )


if __name__ == "__main__":
    result = run(**vars(impulse.source.parser().parse_args()))
    (HERE / "angular.json").write_text(
        json.dumps(result, allow_nan=False).replace('}, "L', '},\n"L') + "\n"
    )
