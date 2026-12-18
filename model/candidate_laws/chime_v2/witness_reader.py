"""Read an observer package using NumPy and the Python standard library only.

No dynamical law, requested spectrum, service graph, source model, seeds,
hidden meters, simulator imports or theoretical filter in fit() or score().
"""

import base64
import hashlib
import json
import math
from pathlib import Path
import zlib
import numpy as np

FOLDER = Path(__file__).parent / "witness"
FIELDS = {
    "edge",
    "rate",
    "early",
    "kick",
    "late",
    "scale",
    "stamp_home_writes",
    "stamp_early",
    "stamp_late",
    "home_sha",
}


def load(file):
    with np.load(file, allow_pickle=False) as p:
        if set(p.files) != FIELDS:
            raise ValueError("unexpected input column")
        rows, first, last = [p["stamp_" + s] for s in ["home_writes", "early", "late"]]
        if not (
            np.all(rows[0] == 1)
            and np.all(np.diff(rows, axis=0) == 1)
            and np.array_equal(rows[-1], last)
            and np.array_equal(rows[len(p["edge"][0]) - 1], first)
            and np.ptp(last - first) == 0
        ):
            raise ValueError("inconsistent clock")
        scale = float(p["scale"])
        y, j, r = [p[key].astype(float) for key in ("early", "kick", "late")]
        if y.shape != j.shape or y.shape != r.shape or not np.all(abs(j) == 1):
            raise ValueError
        X = np.column_stack(
            [p[key].reshape(len(y), -1) / scale for key in ("edge", "rate")]
        )
        return dict(
            X=np.column_stack([np.ones(len(y)), X]),
            y=y / scale,
            j=j,
            r=r / scale,
            lag=int(last[0] - first[0]),
            sha=str(p["home_sha"]),
        )


def solve(design, read):
    return np.linalg.solve(design.T @ design, design.T @ read)


def fit(p):
    """First half only. Predict both endpoint means from the pre-release columns."""
    size = len(p["X"]) // 2
    x, y, j, r = [p[k][:size] for k in ("X", "y", "j", "r")]
    early = solve(x, y)
    late = solve(np.column_stack([x, j]), r)
    return early, late[: x.shape[1]], late[x.shape[1] :].T


def held(p, coefs):
    a, b, H = coefs
    size = len(p["X"]) // 2
    x, y, j, r = [p[k][size:] for k in ("X", "y", "j", "r")]
    return y - x @ a, j, r - x @ b


def sym(v):
    return (v + v.T) / 2


def norm(x):
    return float(np.linalg.norm(x))


def estimate(p):
    h1 = fit(p[0])[2]
    h2 = fit(p[1])[2]
    n = len(h1)
    h = float(h1.trace() / n)
    step = sym(h2) / h
    # Response recurrence with a single symmetric matrix. No lag-three report.
    h3 = h * (step @ step - np.eye(n))
    # Data-driven separation of smaller and larger off-diagonal readings.
    ix = np.triu_indices(n, k=1)
    upper = step[ix]
    centers = np.array([upper.min(), upper.max()])
    for _ in range(20):
        group = (upper > centers.mean()).astype(int)
        centers = np.array([upper[group == i].mean() for i in (0, 1)])
    links = [(int(a), int(b)) for a, b in zip(*ix) if step[a, b] > centers.mean()]
    return step, h, h3, links, centers


def score(p, forecast):
    y, j, r = held(p, fit(p))
    H = solve(j, r).T
    delta = j @ forecast.T
    return dict(
        held_response_norm=norm(H),
        prediction_norm=norm(forecast),
        residual_matrix_norm=norm(H - forecast),
        null_rms=float(np.sqrt(np.mean(r * r))),
        prediction_rms=float(np.sqrt(np.mean((r - delta) ** 2))),
        shuffled_rms=float(np.sqrt(np.mean((r - np.roll(delta, 1, axis=0)) ** 2))),
        omitted_rms=float(np.sqrt(np.mean((p["r"][len(y) :] - delta) ** 2))),
    )


def powers(p, w, shuffle=False):
    """Use only empirically measured kick response, never a model frequency."""
    fit_y, fit_r, response = fit(p)
    y, j, r = held(p, (fit_y, fit_r, response))
    h = float(w @ response @ w)
    if shuffle:
        j = np.roll(j, 1, axis=0)
        h = float(np.mean((j @ w) * (r @ w)))
    x = y @ w
    u = (r - j @ response.T) @ w
    # Further independent split for single-reading variances.
    half = len(u) // 2

    def orders(a):
        v = a[:half].var()
        t = a[half:]
        return [1, t, t * t - v, t**3 - 3 * v * t, t**4 - 6 * v * t * t + 3 * v * v]

    a, b = orders(x), orders(u)

    def product(i, j):
        return sum(
            math.comb(i, k)
            * math.comb(j, k)
            * math.factorial(k)
            * (-0.5j * h) ** k
            * a[i - k]
            * b[j - k]
            for k in range(min(i, j) + 1)
        )

    def report(v):
        blocks = v.reshape(32, -1).mean(axis=1)
        return dict(
            mean=[float(blocks.real.mean()), float(blocks.imag.mean())],
            conditional_se=[
                float(z.std(ddof=1) / np.sqrt(len(z)))
                for z in (blocks.real, blocks.imag)
            ],
        )

    v = (x - 0.5j * (j @ w)) * (r @ w)
    pieces = v.reshape(4, -1).mean(axis=1)

    def pair(z):
        return [float(z.real), float(z.imag)]

    return dict(
        kick_calibration=h,
        linear=report(v),
        alpha_from_pairs=pair(4 * pieces[0] * pieces[1]),
        beta_from_pairs=pair(128 * np.pi**2 * np.prod(pieces)),
        alpha_polynomial=report(2 * product(2, 2)),
        beta_polynomial=report(16 * np.pi**2 / 3 * product(4, 4)),
        mixed=report(4 * np.pi * np.sqrt(2 / 3) * product(2, 4)),
    )


def check_homes(folder, sha, links):
    """Open the answer key only after the graph and all forecasts are fixed."""
    home = json.loads((folder / "homes.json").read_text())
    data = zlib.decompress(base64.b64decode(home["records"]))
    if hashlib.sha256(data).hexdigest() != sha or home["records_sha256"] != sha:
        raise ValueError("wrong settlement")
    n = len(home["faces"])
    row = np.frombuffer(data, np.uint8).reshape(n, home["passes"], 3)
    a, b, c, d = [row // k % 3 for k in [27, 9, 3, 1]]
    if (
        np.any(row >= 81)
        or np.any(a + b != c + d)
        or np.any(abs(c.astype(int) - d) > 1)
    ):
        raise ValueError("illegal repair")
    start = np.array(home["initial_loads"])
    if not np.array_equal(a[:, 0, 0], start) or not np.array_equal(
        a.reshape(n, -1)[:, 1:], c.reshape(n, -1)[:, :-1]
    ):
        raise ValueError("discontinuous load")
    for i, peers in enumerate(home["partners"]):
        for slot, j in enumerate(peers):
            k = home["partners"][j].index(i)
            if not np.array_equal(a[i, :, slot], b[j, :, k]) or not np.array_equal(
                c[i, :, slot], d[j, :, k]
            ):
                raise ValueError("unmatched receipt")
    states = np.column_stack([start, c[:, :, -1]])
    flags = (states == 0).any(axis=0).astype(int) + 2 * (states == 2).any(
        axis=0
    ).astype(int)
    if (
        not np.all(flags[:-1] == 3)
        or flags[-1] == 3
        or flags.tolist() != home["stop_flags"]
    ):
        raise ValueError("wrong stop")
    edges = {
        tuple(sorted((u, v)))
        for face in home["faces"]
        for u, v in zip(face, face[1:] + face[:1])
    }
    return dict(
        homes=n,
        passes=home["passes"],
        visits=int(row.size // 2),
        source=sha,
        true_links=len(edges),
        found=len(set(links) & edges),
        false=len(set(links) - edges),
        missing=len(edges - set(links)),
    )


def run(folder=FOLDER):
    paths = [folder / (x + ".npz") for x in ["1", "2", "3", "off"]]
    p = [load(path) for path in paths]
    if [r["lag"] for r in p] != [1, 2, 3, 3] or len({r["sha"] for r in p}) != 1:
        raise ValueError("mixed trial")
    step, h, forecast, links, centers = estimate(p[:2])
    spectrum, axes = np.linalg.eigh(step)
    # Second-largest eigenvalue is a detector chosen from training data only.
    w = axes[:, -2]
    tests = dict(
        held=score(p[2], forecast),
        phase_disabled=score(p[3], forecast),
        third_lag=powers(p[2], w),
        shuffled=powers(p[2], w, True),
    )
    result = dict(
        estimated_first_response=h,
        cluster_means=centers.tolist(),
        learned_recurrence_eigenvalues=spectrum.tolist(),
        learned_links=links,
        observations=tests,
        verification=check_homes(folder, p[0]["sha"], links),
    )
    result["hashes"] = {
        f.name: hashlib.sha256(f.read_bytes()).hexdigest()
        for f in paths + [folder / "homes.json"]
    }
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    dest = FOLDER.parent / "witness.json"
    result = run()
    if parser.parse_args().write:
        dest.write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
    elif result["hashes"] != json.loads(dest.read_text())["hashes"]:
        raise ValueError("changed data")
    print(
        result["verification"],
        result["observations"]["held"],
        result["observations"]["phase_disabled"],
    )
