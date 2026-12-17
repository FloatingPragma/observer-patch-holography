"""One freely parked interval versus registered Maxwell translations, from signs."""

import json
from math import asin, exp

import numpy as np

from . import joint_plan as jp
from . import light_weyl as w
from . import outer_echo as ext
from .registration import HERE, digest

PIN = "aad01e4d5d6952b6d519272acc08f4698e514826b20c09dd7bb8be38fe3d4f22"
TAPS = [["P", 4], ["W", 2], ["W", 3]]
N = 2**58
EPS = 1.5e-7
RADIUS = 2.7e-6


def times(data):
    q = jp.units(data["standard"])
    marks = [jp.cross(m) for m in data["marks"]]
    ans = []
    for y in marks[1:]:
        gap = np.angle(y / marks[0])
        loss = jp.budget(marks[0]) + jp.budget(y)
        support = [
            i
            for i in range(1, 11)
            if abs(gap - i * q["passive_price"]) <= loss + i * q["price_radius"]
        ]
        if len(support) != 1:
            raise ValueError("Unresolved local clock")
        ans.append(support[0])
    return {"stops": ans, "idle": q["idle"]}


def decode(raw):
    assert raw["trials"] == N and raw["push"] == 0.5 and raw["probe"] == 1 / 16
    assert raw["exterior"] == TAPS and raw["peak"] < 1
    z = 2 * np.asarray(raw["records"], float) / N - 1
    assert z.shape == (10, 2, 436, 2) and np.max(abs(z)) < 1
    risk = 2 * z.size * exp(-N * (2e-8) ** 2 / 2)
    assert risk < 1e-19
    x = z[..., 0] + 1j * z[..., 1]
    vis = float(abs(x).min())
    assert vis > 0.92 and np.max(abs(abs(x[:, 1]) - abs(x[:, 0]))) < 2 * EPS
    # Opposite kicks at the same stop. No reversing of physical waits.
    coefficient = 4 * raw["push"] * raw["probe"]
    radius = 2 * asin(EPS / vis) / coefficient
    assert radius < RADIUS
    phase = np.angle(x[:, 0] / x[:, 1])
    samples = phase / coefficient
    m = samples[:, :400].reshape(10, 2, 2, 10, 10).transpose(0, 1, 2, 4, 3)
    exterior = samples[:, 400:].reshape(10, 4, 3, 3)
    return (
        m,
        exterior,
        {"visibility": vis, "risk": risk, "radius": radius, "settings": z.size},
    )


def volume(a, eps):
    # Eigenvalues of inv(measured) times the perturbation have
    # modulus bounded by the maximum row sum.
    err = 10 * eps * np.linalg.norm(np.linalg.inv(a), ord=np.inf, axis=(-2, -1))
    assert np.max(err) < 0.01
    return [abs(np.linalg.det(a)) * (1 + s * err) ** 10 for s in (-1, 1)]


def inner(m, h):
    data, later = m[:, 0], m[:, 1]
    loops = w.get(w.RAW)
    omega, eps = w.phase_loop(loops["labs"][h], loops["loop_scale"])
    lo, hi = volume(omega, eps)
    a, b = volume(data, RADIUS)
    # Perturb both inversions in spectral norm. epsilon per entry
    # contributes at most ten epsilon for these ten-square matrices.
    n = np.linalg.norm(np.linalg.inv(omega), 2)
    r1, r2 = (np.linalg.solve(omega, batch) for batch in (data, later))

    def norm(x):
        return np.linalg.norm(x, ord=2, axis=(-2, -1))

    u, v = [
        n * (10 * RADIUS + 10 * eps * norm(y)) / (1 - 10 * eps * n) for y in (r1, r2)
    ]
    cost = v + (2 * norm(r1) + u) * u
    singular = np.linalg.svd(r2 - r1 @ r1, compute_uv=False)
    assert np.min(singular[:, 2] - cost) > 0.73
    assert np.min(singular[:, 5] - cost) > 0
    ratios = abs(np.linalg.det(data) / np.linalg.det(omega))
    interval = [float(np.min(a / hi)), float(np.max(b / lo))]
    assert interval[0] > 3.75 and interval[1] < 3.81
    assert np.all((a / hi < 34 / 9) & (34 / 9 < b / lo))
    diag = data.diagonal(axis1=1, axis2=2)
    assert np.all(diag[:, 5:] > 1 + RADIUS)
    assert np.min(abs(diag[:, 0] - diag[:, 1])) > 0.20 + 2 * RADIUS
    assert np.max(np.ptp(data, axis=0)) < 2 * RADIUS
    return {
        "measured_matrix": data[0].tolist(),
        "second_wait": later[0].tolist(),
        "return_singular_values": singular[0].tolist(),
        "return_allowance": float(max(cost)),
        "diagonals": diag[0].tolist(),
        "P_prime_min": float(min(diag[:, 5]) - RADIUS),
        "determinant_ratio_range": [float(min(ratios)), float(max(ratios))],
        "determinant_enclosure": interval,
        "max_spread": float(np.max(np.ptp(data, axis=0))),
    }


def pilot(tape):
    assert tape["trials"] == ext.SHOTS and tape["band"] == 64
    rows = []
    for h, j in TAPS:
        p = tape["surveys"][h]["pilots"]
        held = 128 * (np.array(p["V"], float) - np.array(p["X"], float)) / ext.SHOTS
        # Disjoint electric contacts. A stationary VX offset has no
        # effect on these readings before the first magnetic shear.
        rows.append(-9 * np.diff(np.r_[0, held[:, j]]))
    return np.asarray(rows).T


def check_exterior(data, outer):
    bank = pilot(outer)
    cost = 36 * ext.EPS + RADIUS
    active = data[..., 2]
    gap = abs(active[:, 1:] - bank[:3])
    assert gap.max() < cost
    assert abs(data[:, 0]).max() < RADIUS
    assert np.all(abs(active[:, 1]) < RADIUS)
    # W3 is reserved. Even one of the other panels identifies the
    # nonzero lags among all ten positive candidates.
    identified = []
    for j in (0, 1):
        match = abs(active[:, 2:, j, None] - bank[None, None, :, j]) < cost
        assert np.all(match.sum(axis=2) == 1)
        slots = np.flatnonzero(match[0, 0]) + 1
        assert slots.tolist() == [2]
        ans = 1 + match.argmax(axis=2)
        assert np.all(ans == [2, 3])
        identified.append(ans[0].tolist())
    assert np.max(abs(data[..., 0] - data[..., 1])) < 2 * RADIUS
    assert np.max(abs(data[:, 1, 2])) < RADIUS
    assert np.min(abs(data[:, 1, :2, :2])) > 0.39
    assert np.min(abs(data[:, 2, 2, :2])) > 0.09
    assert abs(active[:, 2, 2]).max() < RADIUS and abs(active[:, 3, 2]).min() > 0.011
    return {
        "contacts": [outer["panels"][h][i] for h, i in TAPS],
        "comparison": ["P-prime_P", "P-prime_W", "VX/3"],
        "observed": data[0].tolist(),
        "largest_spread": float(np.ptp(data, axis=0).max()),
        "stationary_forecasts": bank.tolist(),
        "unique_positive_lags": identified,
        "pilot_gap": float(gap.max()),
        "allowance": cost,
        "held_out_W3_gap": float(gap[:, :, 2].max()),
    }


def face_return(tape, contact):
    assert (
        tape["trials"] == N
        and tape["push"] == 0.5
        and tape["probe"] == 1 / 16
        and tape["peak"] < 1
    )
    x = np.asarray(tape["records"], float) * 2 / N - 1
    assert x.shape == (10, 2, 6, 12, 2) and np.max(abs(x)) < 1
    z = x[..., 0] + 1j * x[..., 1]
    v = float(abs(z).min())
    assert v > 0.8 and 16 * asin(EPS / v) < 3e-6
    lag = 8 * np.angle(z[:, 0] / z[:, 1])
    # Integer incidence recovers the exact inner block. The native
    # response branch is independently checked against the archived fan.
    g = np.rint(3 * lag[:, :, :6])
    assert abs(3 * lag[:, :, :6] - g).max() < 9e-6 and np.all(g == g[0])
    assert np.all(g == g.transpose(0, 2, 1))
    gains = contact["gains"]
    matrix = 6 * g - 9 * lag[:, :, 6:] - (g * gains) @ g
    bound = 6 * 9 * 3e-6 + np.linalg.norm(g[0], 2) ** 2 * 24 * 3e-7
    rank = min(np.linalg.eigvalsh((matrix + matrix.transpose(0, 2, 1)) / 2)[:, 0])
    assert rank > bound
    return {
        "inner": g[0].tolist(),
        "matrix": matrix[0].tolist(),
        "minimum": float(rank),
        "allowance": float(bound),
        "visibility": v,
        "signs": x.size,
        "sampling_risk": 2 * x.size * exp(-N * (2e-8) ** 2 / 2),
    }


def make():
    facefile = digest(HERE / "light_wait_faces.json")
    assert (
        facefile == "a6d3388ea34b4821ea39d683b8678dd159d9187e4859f992d2770ba55b727f44"
    )
    faces = face_return(
        w.get("light_wait_faces"),
        w.get("inner_inverse")["checks"][0]["inner"]["contact"],
    )
    raw = w.get("light_wait_signs")
    assert digest(HERE / "light_wait_signs.json") == PIN
    for k, base in [
        ("source", "packet_returns"),
        ("calibration", "outer_returns"),
        ("plan", w.PLAN),
    ]:
        assert raw[k] == digest(HERE / (base + ".json"))
    m, t, quality = decode(raw)
    clocks = {h: times(r) for h, r in raw["clocks"].items()}
    assert all(v["stops"] == [5, 6, 7, 8] for v in clocks.values())
    assert max(r["idle"][0] for r in clocks.values()) < min(
        r["idle"][1] for r in clocks.values()
    )
    result = {h: inner(m[:, :, i], h) for i, h in enumerate("PW")}
    return {
        "face_sha256": facefile,
        "outer_return": faces,
        "manifest_sha256": raw["manifest_sha256"],
        "record_sha256": PIN,
        "clocks": clocks,
        "quality": quality,
        "records": result,
        "exterior": check_exterior(t, w.get("outer_returns")),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":"), allow_nan=False))
