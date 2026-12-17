"""Infer motion from one electric bin and complete the location comparison with a phase."""

import json
from itertools import combinations
from math import exp

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx

from . import rail_clock as clock
from . import rail_motion as motion
from .registration import HERE, digest

# Pivoted QR and determinant exchanges on the calibrated effects alone.
# Freeze the schedule so that tie breaking is independent of BLAS.
FREE = [
    1,
    3,
    14,
    19,
    20,
    22,
    26,
    33,
    34,
    38,
    43,
    46,
    69,
    73,
    81,
    89,
    91,
    96,
    100,
    108,
    112,
    132,
    133,
    136,
    147,
    154,
    174,
    209,
    212,
    231,
    239,
    246,
    276,
    286,
    294,
    310,
    311,
    313,
    346,
    358,
    367,
    405,
    415,
    420,
    424,
    427,
    429,
    462,
    464,
    479,
    487,
    489,
    496,
    498,
    499,
    506,
    507,
    514,
    551,
    567,
    576,
    593,
    598,
    599,
    600,
    625,
    635,
    666,
    667,
    686,
    704,
    710,
    712,
    719,
    729,
    730,
    740,
    747,
    764,
    767,
    783,
    784,
    821,
    822,
    823,
    828,
    830,
    838,
    840,
    861,
    871,
    878,
    893,
    897,
    899,
    902,
    908,
    914,
    920,
    925,
    933,
    935,
    940,
    942,
    950,
    966,
    987,
    1005,
    1011,
    1012,
    1013,
]
FLIP = [15, 124, 325, 335, 503, 510, 618, 882, 896]
PAIRS = list(combinations(range(11), 2))
EPS = 9e-5
H, F = 6, 10


def load():
    raw = json.loads((HERE / "rail_blind.json").read_bytes())
    survey = motion.read("rail_motion")
    rail = motion.read("rail_signals")
    assert all(survey["source"][k] == raw[k] for k in survey["source"])
    assert (
        raw["signals_sha256"]
        == digest(HERE / "rail_signals.json")
        == survey["inputs"]["rail_signals.json"]
    )
    assert raw["guide"] == survey["guide"] == rail["guide"]
    assert raw["shots"] == 2**30
    return raw, survey, rail


def apparatus(rail):
    s = clock.sector(rail)
    order = np.array(s.words)[:, [s.owners.index(k) for k in rail["guide"]]].argmax(0)
    # H and F are the last two, equally priced leaves at E.
    last = [s.edges[j] for layer in s.layers[-2:] for j in layer]
    guide = rail["guide"]
    assert last == [(guide[5], guide[H]), (guide[5], guide[F])]
    assert s.electric[order[H]] == s.electric[order[F]]
    U = clock.enclose(s)
    return acb_mat([[U[int(i), int(j)] for j in order] for i in order])


def stationary(U):
    """Quantify the remaining ambiguity and the minimum number of phase settings."""
    eig, V = U.eig(right=True)
    keys = sorted(range(11), key=lambda j: eig[j].arg())
    z = [eig[j] for j in keys]
    norm = [sum(abs(V[x, i]) ** 2 for x in range(11)) for i in keys]
    Z = [
        [abs(V[x, i]) ** 2 / a for i, a in zip(keys, norm, strict=True)]
        for x in range(11)
    ]
    assert all((a - b).contains(0) for a, b in zip(Z[H], Z[F], strict=True))
    base = arb_mat([r[:10] for r in Z[:10]])
    det = abs(base.det())
    assert det > 0
    v = (base.inv() * arb_mat([[-r[10]] for r in Z[:10]])).entries() + [arb(1)]
    d = [r / sum(abs(q) for q in v) for r in v]
    assert all(sum(a * b for a, b in zip(row, d, strict=True)).contains(0) for row in Z)
    w = Z[0]
    assert min(w) > 0
    ratios = [
        acb(1),
        *[x / y for i, x in enumerate(z) for j, y in enumerate(z) if i != j],
    ]
    separation = min(abs(x - y) for x, y in combinations(ratios, 2))
    assert separation > 0.00087

    def detect(t):
        u = [q * acb(0, t * r.arg()).exp() for q, r in zip(w, z, strict=True)]
        return abs(
            4
            * (sum(u).conjugate() * sum(a * b for a, b in zip(d, u, strict=True))).real
        )

    minimum = min(detect(t) for t in range(2, 1024))
    assert minimum > 0
    # A stationary mode and a distribution over two others with identical G records.
    by_weight = sorted(range(11), key=w.__getitem__)

    def example(t):
        i, j, k = t
        a = (w[k] - w[j]) / (w[k] - w[i])
        dev = [abs(row[j] - a * row[i] - (1 - a) * row[k]) for row in Z]
        q = max(range(11), key=dev.__getitem__)
        return dev[q], a, q

    trio = max(combinations(by_weight, 3), key=lambda t: float(example(t)[0]))
    diff, a, q = example(trio)
    return {
        "position_minor_lower": clock.lower(det),
        "line_separation_lower": clock.lower(separation),
        "flip_on_invisible_direction_min_lower": clock.lower(minimum),
        "equal_G": {
            "spectral_labels": [k + 1 for k in trio],
            "mixture_first_weight": float(a),
            "common_G": float(w[trio[1]]),
            "site": motion.LABELS[q],
            "gap_lower": clock.lower(diff),
        },
    }


def feature(row):
    return [abs(a) ** 2 for a in row] + [
        r
        for i, j in PAIRS
        for c in [row[i].conjugate() * row[j]]
        for r in (c.real, c.imag)
    ]


def certify(U):
    """Compute all score coefficients in interval arithmetic before reading any rates."""
    powers = [U]
    for _ in range(9):
        powers.append(powers[-1] * powers[-1])

    def propagate(t):
        m = acb_mat(np.eye(11, dtype=int).tolist())
        for i, u in enumerate(powers):
            if t & (1 << i):
                m = m * u
        return m.tolist()

    def sight(t, phase):
        r = propagate(t)[0]
        r[0] *= phase
        return feature(r)

    assert len(FREE) == 111 and len(FLIP) == 9 and min(FLIP) > 10
    basis = arb_mat(
        [
            [1] * 11 + [0] * 110,
            *[sight(t, 1) for t in FREE],
            *[sight(t, -1) for t in FLIP],
        ]
    )
    inv = basis.inv()
    stationary_test = stationary(U)
    stationary_test["determinant_lower"] = clock.lower(abs(basis.det()))
    assert stationary_test["determinant_lower"] > 0
    targets = [feature(row) for n in range(11) for row in propagate(n)]
    targets.extend(
        sight(n, phase) for phase in (-1, acb(0, 1), acb(0, -1)) for n in range(11)
    )
    C = arb_mat(targets) * inv
    for j in range(112, 121):
        for n in range(11):
            assert (C[11 * n + H, j] - C[11 * n + F, j]).contains(0)
        for i in range(110):
            assert (C[11 + i, j] - C[i, j]).contains(0)
    # Work subsequently in double precision with a conservative score allowance.
    c = np.array([[float(x) for x in row] for row in C.tolist()])
    assert max(abs(x - y) for x, y in zip(C.entries(), c.flat, strict=True)) < 1e-12
    return c[:121].reshape(11, 11, 121), c[121:].reshape(3, 11, 121), stationary_test


def free(c):
    # Follows from the spectral cancellation, not a small-coefficient cutoff.
    assert np.max(abs(c[..., 112:])) < 1e-12
    return c[..., :112]


def predict(c, y):
    t = c[..., 1:]
    return c @ y[: c.shape[-1]], EPS * np.linalg.norm(t, axis=-1) + 1e-9 * abs(t).sum(
        axis=-1
    ) + 1e-8


def rates(row, shots):
    return np.r_[
        1, np.array(row["origin"])[FREE] / shots, np.array(row["flip"])[FLIP] / shots
    ]


def infer(y, chart, sites, gates):
    xyz = np.array(chart["positions"])
    prob, dp = predict(sites, y)
    inc, di = predict(free(np.diff(sites, axis=0)), y)
    leaf, dl = predict(free(sites[:, H] - sites[:, F]), y)
    pos = np.einsum("nrx,rk->nkx", sites, xyz)
    centre, error = predict(pos, y)
    step, bands = predict(free(np.diff(pos, axis=0)), y)
    shots, dc = predict(gates, y)
    return {
        "prob": prob,
        "error": dp,
        "delta_prob": inc,
        "delta_prob_error": di,
        "H_minus_F": leaf,
        "H_minus_F_error": dl,
        "means": centre,
        "means_error": error,
        "displacement": step,
        "displacement_error": bands,
        "gate_rates": shots,
        "gate_error": dc,
    }


def spatial(p, chart):
    # Sylvester's criterion on all ten estimated displacements.
    with ctx.workprec(150):
        D = arb_mat(p["displacement"].tolist())
        gram = (D.transpose() * D).tolist()
        for i in range(3):
            gram[i][i] -= arb(1) / 100
        assert all(
            arb_mat([row[:i] for row in gram[:i]]).det() > 0 for i in range(1, 4)
        )
        err = sum(arb(t) ** 2 for t in p["displacement_error"].flat).sqrt()
        # A,B,C,J outside G,H,F span the full affine chart.
        frame = arb_mat([[1, *chart["positions"][i]] for i in [1, 2, 3, 7]])
        assert abs(frame.det()) > 0.46
        return {
            "singular_lower": clock.lower(arb(1) / 10 - err),
            "affine_minor_lower": clock.lower(abs(frame.det())),
        }


def agreement(pred, survey):
    W = np.array(survey["alignment"]["orthogonal"])
    v = np.array(survey["alignment"]["translation"])
    a, b = pred["P"], pred["Q"]
    out = {}
    for name, t in [("means", v), ("displacement", 0)]:
        miss = abs(a[name] @ W + t - b[name])
        radius = a[name + "_error"] @ abs(W) + b[name + "_error"]
        assert (miss < radius).all()
        out[name] = float(np.linalg.norm(miss, axis=1).max())
    return out


def held(row, n, chart, p):
    times = chart["times"]
    truth = np.array(row["held"]) / n
    assert np.all(truth.sum(1) == 1)
    xyz = np.array(chart["positions"])
    direct = truth @ xyz
    extent = np.ptp(xyz, axis=0)
    checks = {}

    def check(name, target, eps):
        dev = abs(target - p[name])
        allowance = eps + p[name + "_error" if name != "prob" else "error"]
        assert (dev < allowance).all()
        checks[name] = {
            "max_error": float(dev.max()),
            "max_allowance": float(allowance.max()),
            "worst_fraction": float((dev / allowance).max()),
        }

    check("prob", truth, EPS)
    check("delta_prob", np.diff(truth, axis=0), 2 * EPS)
    check("H_minus_F", truth[:, H] - truth[:, F], 2 * EPS)
    check("means", direct, extent * EPS)
    check("displacement", np.diff(direct, axis=0), 2 * extent * EPS)
    gate = np.array([row["flip"][:11], row["plus_i"]]) / n
    pred = p["gate_rates"]
    err = p["gate_error"]
    assert np.all(abs(gate - pred[:2]) < err[:2] + EPS)
    contrast = abs(gate[1] - pred[2]) - err[2] - EPS
    distinct = abs(gate[1] - gate[0]) - 2 * EPS
    checks["gates"] = {
        "max_error": float(abs(gate - pred[:2]).max()),
        "max_allowance": float(err[:2].max() + EPS),
        "opposite_sign_margin": float(contrast.max()),
        "sign_stop": int(contrast.argmax()),
        "flip_vs_i_margin": float(distinct.max()),
    }
    secants = []
    for t, d in enumerate(p["displacement"]):
        a, b = times[t : t + 2]
        r = np.linalg.norm(p["displacement_error"][t])
        seq = motion.secant(np.zeros(3), d, a, b, r / 2)
        obs = motion.secant(
            direct[t], direct[t + 1], a, b, EPS * np.linalg.norm(extent)
        )
        for fld in ["speed", "velocity"]:
            v, w = np.array(seq[fld]), np.array(obs[fld])
            assert np.all(
                np.maximum(v[..., 0], w[..., 0]) <= np.minimum(v[..., 1], w[..., 1])
            )
        secants.append(seq)
    assert contrast[3] > 0.1045
    return {
        "checks": checks,
        "held_sign_at_three": {
            "observed": float(gate[1, 3]),
            "predicted": float(pred[1, 3]),
            "opposite": float(pred[2, 3]),
        },
        "spatial": spatial(p, chart),
        "secants": secants,
        "moving_intervals": int(sum(t["speed"][0] > 0 for t in secants)),
        "rates": {k: v.tolist() for k, v in p.items()},
    }


def make():
    raw, survey, rail = load()
    n = raw["shots"]
    with ctx.workprec(224):
        sites, gates, proof = certify(apparatus(rail))
    predictions = {
        home: infer(rates(row, n), survey["panels"][home], sites, gates)
        for home, row in raw["panels"].items()
    }
    reports = {
        home: held(row, n, survey["panels"][home], predictions[home])
        for home, row in raw["panels"].items()
    }
    risk = 2 * 4096 * exp(-2 * n * (EPS - 1e-9) ** 2)
    return {
        "source": survey["source"],
        "guide": survey["guide"],
        "inputs": {
            s: digest(HERE / s)
            for s in ("rail_signals.json", "rail_blind.json", "rail_motion.json")
        },
        "scope": "2a to 2b. Unknown common eleven-site preparation. Signed return, local phase and calibrated material chart.",
        "shots": n,
        "schedules": {"free": FREE, "flip": FLIP},
        "proof": proof,
        "eps": EPS,
        "sampling_failure_upper": risk,
        "agreement": agreement(predictions, survey),
        "panels": reports,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
