"""Compare reconstructed local modular frequencies with signed echoes."""

from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix

from ..row_26 import cap_mix, smooth_cap
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
SHOTS = (0, 4096)
REGIONS = {346: [126, 127, 128], 84: [39, 40, 41], 87: [7, 40, 41]}


def conditional(m, occ):
    cov = (m * np.tile(0.5 + occ, 2)) @ m.T
    return cov[:-1, :-1] - np.outer(cov[:-1, -1], cov[-1, :-1]) / cov[-1, -1]


def frequencies(v):
    L = np.linalg.cholesky(v)
    n = len(v) // 2
    nu = np.linalg.eigvalsh(1j * L.T @ cap_mix.symp(np.eye(len(v))) @ L)[n:]
    require(nu[0] > 0.5, "faithful conditional reference required")
    return np.log1p(1 / (nu - 0.5))


def readings(g, occ):
    out = {}
    for site, ids in REGIONS.items():
        incident = (g["seams"] == site).any(axis=1)
        require(
            np.flatnonzero((g["curl"][incident] != 0).any(axis=0)).tolist() == ids,
            "changed faces",
        )
        v = conditional(cap_mix.cap(g, ids), occ)
        out[str(site)] = frequencies(v)
    return out


def train(g):
    """Two independent sign bits, fresh meters and a single shear per return."""
    c = csr_matrix(g["curl"])
    h = (c.T @ c).tocsr() / 3
    a, b, tag = np.array(np.meshgrid([-1.0, 1.0], [-1.0, 1.0], [0.0, 1.0])).reshape(
        3, -1
    )
    q = np.zeros((len(g["area"]), 8))
    p = np.zeros_like(q)
    out = []
    for stop, (n, sign) in enumerate(zip(SHOTS, [a, b], strict=True)):
        if stop:
            for _ in range(n - SHOTS[stop - 1] - 4):
                p -= h @ q
                q += p / (3 * g["area"][:, None])
        q[127] += sign * 0.1
        f = []
        back = []
        for i in range(1, 5):
            p -= h @ q
            q += p / (3 * g["area"][:, None])
            f.append(float(p[40] @ sign / 0.8))
            back.append((p[126:129] @ (sign * (2 * tag - 1)) / 0.4).tolist())
            if i == 2:
                q[40] += tag * p[40]
        out.append(dict(send=n, forward=f, echo=back))
    return out


def run():
    src, g, _, _, _ = cap_mix.chart_data()
    data = Path(smooth_cap.__file__).with_suffix(".json").read_bytes()
    require(src == json.loads(data)["source"], "chart mismatch")
    rows = {}
    occ = np.zeros(len(g["omega"]))
    blank = readings(g, occ)
    for name, weights in [
        ("slow", [1, 0, 0]),
        ("three", [1 / 3] * 3),
        ("ninth", [0] * 8 + [1]),
        ("ninth_twice", [0] * 8 + [2]),
    ]:
        occ.fill(0)
        occ[: len(weights)] = weights
        ks = readings(g, occ)
        scales = {site: ks[site] / base for site, base in blank.items()}
        rows[name] = dict(
            added_energy=float(occ @ g["omega"]),
            envelope=[
                float(min(scales["84"]) / max(scales["346"])),
                float(max(scales["84"]) / min(scales["346"])),
            ],
            gaps={site: k.tolist() for site, k in ks.items()},
            local_ratios={site: t.tolist() for site, t in scales.items()},
            relative_84_over_346=(scales["84"] / scales["346"]).tolist(),
        )
    n = SHOTS[1]
    return dict(
        source=src,
        smooth_cap_sha256=sha256(data).hexdigest(),
        vacuum={site: k.tolist() for site, k in blank.items()},
        stations={str(site): ids for site, ids in REGIONS.items()},
        stationary=rows,
        transfers=train(g),
        two_bin_ratio_range=[(n - 1) / (n + 1), (n + 1) / (n - 1)],
        uncertain_emissions_and_receptions=[
            ((n - 1) / (n + 1)) ** 2,
            ((n + 1) / (n - 1)) ** 2,
        ],
        inferred_proper_ratio=None,
        gravitational_bend=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
