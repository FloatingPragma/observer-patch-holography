"""Embed five translated Maxwell comparisons in the measured surface algebra."""

import json
from fractions import Fraction
from math import asin, exp

import numpy as np
from scipy.special import spherical_jn

from . import inner_plan
from .registration import HERE, digest

RAW = "light_weyl_signs"
PLAN = "light_weyl_plan"
SITES = "PVWXT"
EDGES = ["PK", "PV", "WZ", "VX", "XT"]
WIDTH = 0.55
GAIN = 1 / 12
TRIALS = 2**58
EPS = 5e-8


def get(name):
    return json.loads((HERE / (name + ".json")).read_bytes())


def metric(home, sites=SITES):
    pos = home["positions"]
    xyz = np.array([pos[t] for t in sites])
    xyz -= xyz[0]
    direction = xyz[1] / np.linalg.norm(xyz[1])
    return xyz, direction


def gram(home, lag=1.0, spare=False):
    """Exact angular integration for a common electric polarization."""
    xyz, direction = metric(home, SITES + "Z" if spare else SITES)
    nodes, w = np.polynomial.legendre.leggauss(128)
    u = 5 * (nodes + 1)
    weight = 10 * w * u**3 * np.exp(-(u**2))
    k = u / WIDTH
    assert abs(weight.sum() - 1) < 2e-14
    offset = xyz[:, None] - xyz[None, :]
    r = np.linalg.norm(offset, axis=-1)
    p2 = (3 * ((offset @ direction) / (r + np.eye(len(xyz)))) ** 2 - 1) / 2
    z = r[..., None] * k
    angle = spherical_jn(0, z) + p2[..., None] * spherical_jn(2, z)
    t = np.array([0, 0, 0, 0, lag] + ([0.5] if spare else []))
    g = (angle * np.exp(-1j * (t[:, None] - t[None, :])[..., None] * k)) @ weight
    return g


def filters(home, labels, lag=1.0):
    g = gram(home, lag)
    val, u = np.linalg.eigh(g)
    assert val.min() > 0.01
    root = (u * np.sqrt(val)) @ u.conj().T
    assert abs(root @ root - g).max() < 2e-14
    # Recover this five-by-five oriented incidence from measured magnetic pilots.
    pilots = get("inner_pilots")
    held = {s: inner_plan.means(q) for s, q in pilots["pilots"].items()}
    face = [labels.index("Phi" + str(i)) for i in range(1, 6)]
    port = [labels.index(e) for e in EDGES]
    relative = np.array([3 * (held[y][1] - held[x][1])[face] for x, y in EDGES])
    r = np.rint(relative)
    assert abs(r - relative).max() < 2e-6 and abs(np.linalg.det(r)) > 0.99
    b = np.zeros((10, 14))
    b[:5, port] = np.eye(5) / 3
    b[5:, face] = np.linalg.inv(r).T / 3
    # Columns of the Hermitian square root are the creation coefficients.
    f = np.vstack((root.T, 1j * root.T))
    h = np.hstack((f.real, f.imag)) @ b
    return g, root, r, h


def plan():
    pilots = get("inner_pilots")
    frames = get("local_axes")
    assert pilots["manifest_sha256"] == frames["manifest_sha256"]
    p = {s: inner_plan.means(q) for s, q in pilots["pilots"].items()}
    ext = get("outer_echo")
    result = {}
    for home in "PW":
        dates = ext["surveys"][home][0]
        assert dates["source_cut"] == 2
        g, _root, r, h = filters(frames["homes"][home], pilots["labels"])
        shift = p["full"][3] - p["P"][3]
        full = gram(frames["homes"][home], spare=True)
        z = np.linalg.solve(g, full[:5, 5])
        coeff = np.vstack([np.r_[z.real, z.imag], np.r_[-z.imag, z.real]])
        rem = float((1 - np.vdot(full[:5, 5], z)).real)
        assert 0 < rem < 1
        h = np.vstack([h, coeff @ h])
        result[home] = {
            "held_out_Z": coeff.tolist(),
            "residual_Z": rem,
            "incidence": r.tolist(),
            "frame": metric(frames["homes"][home])[0].tolist(),
            "gram_real": g.real.tolist(),
            "gram_imag": g.imag.tolist(),
            "eigenvalues": np.linalg.eigvalsh(g).tolist(),
            "weights": h.tolist(),
            "forecast": (h @ shift).tolist(),
            "radius": (2 * inner_plan.EPS * abs(h).sum(axis=1)).tolist(),
        }
    return {
        "manifest_sha256": frames["manifest_sha256"],
        "inputs": {
            k: digest(HERE / (k + ".json"))
            for k in ("inner_pilots", "outer_echo", "local_axes")
        },
        "sites": SITES,
        "tau": [0, 0, 0, 0, 1],
        "gain": GAIN,
        "width": WIDTH,
        "records": result,
    }


PIN = "c59abbe957d972d6bc3a66057c44eb1a53bf5b2b5092e63782890356f2cdd30c"


def sky_symplectic(record):
    a = np.array(record["gram_real"])
    b = np.array(record["gram_imag"])
    return np.block([[b, a], [-a, b]])


def phase_loop(data, scale):
    # Estimate the symplectic form using four-pulse loops independently
    # of the strict sign records and the geometry in the plan.
    omega = np.zeros((10, 10))
    for key, counts in data["loops"].items():
        i, j = map(int, key.split("-"))
        z = complex(*(2 * np.asarray(counts) / TRIALS - 1))
        assert abs(abs(z) - 1) < EPS
        assert 0 <= i < j < 10 and abs(np.angle(z)) < 0.51
        omega[i, j] = -np.angle(z) / (2 * scale**2)
        omega[j, i] = -omega[i, j]
    assert len(data["loops"]) == 45
    empty = complex(*(2 * np.asarray(data["backtrack"]) / TRIALS - 1))
    assert abs(empty - 1) < EPS
    return omega, asin(EPS / (1 - EPS)) / (2 * scale**2)


def direct(data):
    # Separate cohorts for each real and imaginary sign, keeping
    # the random source answer with each sign. Exact probabilities 1/2.
    m = np.array(data["records"])
    assert (
        m.shape in [(16, 2, 4), (4, 2, 4)]
        and (m.sum(axis=2) == TRIALS).all()
        and m.min() > 0
    )
    t = 2 * (m[:, :, ::2] - m[:, :, 1::2]) / TRIALS
    z = t[:, 0] + 1j * t[:, 1]
    visibility = float(abs(z).min())
    assert visibility > 0.85
    # Per complex value include the nine terminal integration errors,
    # evaluation, probability rounding and sampling.
    radius = 1.5e-7
    assert abs(abs(z[:, 1]) - abs(z[:, 0])).max() < 2 * radius
    phases = np.angle(z[:, 1] / z[:, 0])
    assert abs(phases).max() < 0.01
    return z, visibility, phases / GAIN, 2 * asin(radius / visibility) / GAIN


def compare(raw, cal, lab):
    data = raw["labs"][lab]
    record = cal["records"][lab]
    omega, do = phase_loop(data, raw["loop_scale"])
    expected = sky_symplectic(record)
    gap = float(abs(omega - expected).max())
    assert gap < do and np.linalg.matrix_rank(omega) == 10
    # Recover the positive-frequency Gram matrix from loops alone.
    empirical = omega[:5, 5:] + 1j * omega[:5, :5]
    mn = float(np.linalg.eigvalsh((empirical + empirical.conj().T) / 2).min())
    assert mn - 8 * do > 0.40
    z, vis, delta, err = direct(data)
    pred = np.array(record["forecast"])
    pilot_radius = np.array(record["radius"])
    assert (abs(pred) + pilot_radius).max() < 0.01  # fixes the principal branch
    assert np.all(abs(delta[:12] - pred) < pilot_radius + err)
    assert np.all(abs(delta[:12]) > err)
    # No use of the unobserved orthogonal direction at Z.
    coeff = np.asarray(record["held_out_Z"])
    forecast = coeff @ delta[:10]
    control = delta[10:12]
    assert np.all(abs(forecast - control) < (1 + abs(coeff).sum(axis=1)) * err)
    # Compare the actual phase shift after the source, on either side
    # of the ordered pair. The two orders use fresh cohorts.
    results = {}
    for idx, (i, j) in enumerate(raw["ordered"]):
        a = 12 + 2 * idx
        diff = np.angle(z[a] / z[a + 1])
        phase = -2 * GAIN**2 * omega[i, j]
        assert abs(diff - phase).max() < GAIN * err + 2 * GAIN**2 * do
        assert min(abs(diff)) > 0.003
        assert abs(delta[a : a + 2] - delta[i] - delta[j]).max() < 3 * err
        results[f"{i}-{j}"] = {
            "forecast": float(phase),
            "observed": diff.tolist(),
            "sum_shift": delta[a : a + 2].tolist(),
        }
    # Recover translations of any product in the selected Maxwell algebra.
    # Compare a genuinely alternative alignment that reverses all signs.
    flipped = abs(pred + delta[:12]) - (pilot_radius + err)
    assert flipped.min() > 0
    return {
        "loop_form": omega.tolist(),
        "loop_radius": do,
        "loop_error": gap,
        "minimum_eigenvalue": mn,
        "visibility": vis,
        "shift_radius": err,
        "shifts": delta[:12].tolist(),
        "worst_prediction_error": float(abs(pred - delta[:12]).max()),
        "ordered": results,
        "Z_forecast": forecast.tolist(),
        "Z_observed": control.tolist(),
        "Z_residual_squared": record["residual_Z"],
    }


def extended_plan():
    cal = get(PLAN)
    cfg = get("phase_chart")["support"]
    c = np.zeros((len(cfg["field"]), len(cfg["areas"])))
    for j, (*_, f, g) in enumerate(cfg["field"]):
        c[j, f] = 1
        if g >= 0:
            c[j, g] = -1
    row = c[:, 3] @ c[:, :6]
    ell = float(row.sum())
    assert ell > 0
    base = get("inner_pilots")
    labels = base["labels"]
    port = [labels.index(e) for e in EDGES]
    last = get("inner_last")
    assert last["port"] == "Phi3"
    exact = get("inner_inverse")["strict"]
    displacement = np.array([float(Fraction(t)) for t in exact[3] + [exact[4][11]]])
    records = {}
    for home, rec in cal["records"].items():
        b = np.zeros((2, 15))
        b[0, [11, 14]] = [1, -1]
        b[0, port] = -np.linalg.solve(np.array(rec["incidence"]).T, row[1:]) / 3
        b[0] /= ell
        b[1, 8:14] = 1 / 3
        projection = np.pad(np.array(rec["weights"][-2:]), ((0, 0), (0, 1)))
        full = projection + np.sqrt(rec["residual_Z"]) * b
        records[home] = {
            "pair": b.tolist(),
            "Z": full.tolist(),
            "forecast": (full @ displacement).tolist(),
            "omitted": ((full - projection) @ displacement).tolist(),
        }
    return {
        "manifest_sha256": cal["manifest_sha256"],
        "base": digest(HERE / (PLAN + ".json")),
        "extra": digest(HERE / "inner_last.json"),
        "row": row.tolist(),
        "gain": ell,
        "records": records,
    }


def make():
    raw = get(RAW)
    cal = get(PLAN)
    assert digest(HERE / (RAW + ".json")) == PIN
    assert raw["plan"] == digest(HERE / (PLAN + ".json"))
    assert raw["manifest_sha256"] == cal["manifest_sha256"]
    assert raw["trial_count"] == TRIALS and raw["peak"] < 1
    assert cal["gain"] == GAIN and raw["loop_scale"] == 0.5
    assert raw["ordered"] == [[3, 4], [0, 6]]
    # Simultaneous sampling risk for 184 loop signs and 144 source-sorted signs.
    risk = 2 * 328 * exp(-TRIALS * (3e-8) ** 2 / 8)
    assert risk < 1e-10
    result = {h: compare(raw, cal, h) for h in "PW"}
    extra = get("light_weyl_extra")
    tail = get("light_weyl_tail")
    assert tail["plan"] == digest(HERE / "light_weyl_extra.json")
    assert tail["trials"] == TRIALS and tail["peak"] < 1
    assert extra["base"] == raw["plan"]
    assert extra["manifest_sha256"] == tail["manifest_sha256"] == raw["manifest_sha256"]
    _, vis, zfull, dr = direct(tail)
    for i, h in enumerate("PW"):
        zh = zfull[2 * i : 2 * i + 2]
        assert max(abs(zh - extra["records"][h]["forecast"])) < dr
        assert zh[0] < -dr and result[h]["Z_observed"][0] > dr
        result[h]["full_Z"] = {"observed": zh.tolist(), "radius": dr, "visibility": vis}
    p, w = result.values()
    delta = np.array(p["shifts"]) - w["shifts"]
    gap = float(abs(delta).max())
    assert gap < p["shift_radius"] + w["shift_radius"]
    exact = np.array(list(map(float, map(Fraction, get("inner_inverse")["strict"][3]))))
    for h, r in result.items():
        obs = np.array(r["shifts"])
        weights = cal["records"][h]["weights"]
        assert abs(weights @ exact - obs).max() < r["shift_radius"]
    return {
        "manifest_sha256": cal["manifest_sha256"],
        "plan_sha256": raw["plan"],
        "record_sha256": PIN,
        "sampling_risk": risk,
        "sites": SITES,
        "lab_max_gap": gap,
        "results": result,
    }


if __name__ == "__main__":
    import sys

    value = (
        extended_plan()
        if "--extra" in sys.argv
        else plan()
        if "--plan" in sys.argv
        else make()
    )
    print(json.dumps(value, separators=(",", ":"), allow_nan=False))
