"""A two-owner receiver. Uses square readings and precomputed angles, no source amplitudes."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import solve

SOURCE = Path(__file__).with_name("electric.json")
OUT = SOURCE.with_name("verdict.json")
ANGLE_ERROR = 1e-12
MOMENT_ERROR = 1e-6
# Includes the numerical residual of the dual system and bounded evaluation error.
RESIDUAL = 1e-8


def require(x, why):
    if not x:
        raise ValueError(why)


def expand(x):
    i, x, y, z = np.array(x).T
    return np.stack([i + z, x - 1j * y, x + 1j * y, i - z], axis=-1) / 2


def frequencies(w):
    return np.array(
        [0.0]
        + [i - j for i in w for j in w if i != j]
        + [s * (a + b) for i, a in enumerate(w) for b in w[: i + 1] for s in (-1, 1)]
    )


def filters(w, t, d):
    require(
        len(w) == 26 and all(np.diff(w) > 0) and w[0] > 0 and w[-1] < 1.1,
        "optical lines",
    )
    f = frequencies(w)
    gap = np.min(np.diff(np.sort(f)))
    require(
        len(t) == len(set(t)) == len(f) == 1353
        and np.min(t) > 0
        and np.max(t) <= 262144
        and gap > 1e-5,
        "appointments",
    )
    require(
        np.linalg.norm(d @ d.conj().T - (1 - 2e-7) * np.eye(2)) < 1e-8, "contraction"
    )
    # W = off-diagonal overlap minus trace. L = weighted trace.
    target = np.zeros((len(f), 8), complex)
    target[0] = [-1, 0, 0, -1, 1, 0, 0, 1]
    target[1:651, :4] = np.array(
        [
            np.outer(a.conj(), b).ravel()
            for i, a in enumerate(d.T)
            for j, b in enumerate(d.T)
            if i != j
        ]
    )
    design = np.exp(-1j * np.outer(f, t))
    H = solve(design, target)
    require(np.max(abs(design @ H - target)) < RESIDUAL / 10, "harmonic residual")
    return H[:, :4], H[:, 4:]


def budget(h):
    scale = np.sum(np.linalg.norm(h, axis=1))
    cap = int(np.ceil(scale)) + 1
    require(cap < 180, "conditioning")
    eps = RESIDUAL + 2 * 262144 * ANGLE_ERROR * cap
    # Sum of coefficient norms ≤ 26 (2L+1/2), including anomalous terms.
    return cap, cap * MOMENT_ERROR + 26 * eps * 0.5, 52 * eps


def decode(data):
    t = np.array(data["waits"])
    u = data["unit"]
    require(u == 10**11 and data["phase_unit"] == 10**14, "units")
    D = np.array(data["prediction"]) @ [1.0, 1j] / u
    w = np.array(data["phase"]) / data["phase_unit"]
    H, G = filters(w, t, D)
    nh, ah, bh = budget(H)
    ng, ag, bg = budget(G)
    require(bg < 1, "unstable inversion")
    rows = {}
    for name, r in data["measurements"].items():
        # Stokes components of the reference-weighted second moment.
        y = (expand(r["moments"]) - expand(r["reference"])) / (2 * u)
        require(y.shape == H.shape and r["reference"][0] == u, "complete responses")
        W, L = (np.sum(y * h) for h in (H, G))
        require(abs(W.imag) + abs(L.imag) < 1e-7, "real scores")
        W, L = float(W.real), float(L.real)
        lim = (L + ag) / (1 - bg)
        error = ah + bh * lim
        require(lim >= 0, "negative population")
        rows[name] = dict(
            witness=round(W, 8),
            trace=round(L, 8),
            trace_upper=float(np.ceil(lim * 1e7) / 1e7),
            error=float(np.ceil(error * 1e7) / 1e7),
            lower=float(np.floor((W - error) * 1e7) / 1e7),
        )
    require(
        rows["compensated"]["lower"] > 0 and rows["marked"]["witness"] < 0,
        "receiver control",
    )
    return dict(
        contacts=data["inputs"]["listener"],
        settings=len(t),
        first=int(t.min()),
        last=int(t.max()),
        phase_error=ANGLE_ERROR,
        moment_error=MOMENT_ERROR,
        residual=RESIDUAL,
        filter_caps=[nh, ng],
        measurements=rows,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    raw = SOURCE.read_bytes()
    output = dict(source_sha256=sha256(raw).hexdigest(), **decode(json.loads(raw)))
    text = json.dumps(output, indent=2) + "\n"
    if a.write:
        with OUT.open("x") as f:
            f.write(text)
    else:
        require(OUT.read_text() == text, "changed detector result")
    print(text)
