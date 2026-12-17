"""Clock and area comparison for three collinear null links, plus one interior mark.

Only the source inputs come from v5 follow-ups. The optical readings here are
conditional predictions or direct tests of the geometric implication.
"""

import json
from hashlib import sha256
from math import log, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp

GAIN = 4 / (21 * pi)
LENGTH = 0.8
DRIVE = 1 / 36


def forecast(q, length=LENGTH, split=0.5):
    """Leading terms evaluated at the stated drive, without a remainder bound."""
    w = DRIVE * GAIN * length**2 * q
    return {
        "twice_log_clock_ratio": w,
        "affine_area_deficit": w**2 / 5,
        "split_excess": split * (1 - split**3) * w**2 / 6,
    }


def counts():
    from . import pairing as p

    src = (p.ROOT / "receipt.json").read_bytes()
    manifest = p.ROOT / "../../../../../cloud/receipts/level202-r13952/manifest.json"
    data = json.loads(src)
    assert data["manifest"] == p.SHA == sha256(manifest.read_bytes()).hexdigest()
    cfg = p.p.settings()
    result = {"source_sha256": sha256(src).hexdigest(), "manifest": p.SHA}
    assert not p.p.design()[0][0].any()
    for name in ("ray", "mixture"):
        frames = data[name]["frames"]
        for f, row in zip(cfg[:7], frames[:7], strict=True):
            assert row["normal"] == list(map(str, f.normal))
            assert row["gain"] == str(f.gain)
        assert frames[3]["normal"] == ["5/4", "0", "3/4", "0"]
        assert frames[4]["normal"] == ["5/4", "0", "-3/4", "0"]
        means, var, cap = p.bank(frames)
        for sign in (1, -1):
            weights = np.zeros(7)
            weights[0] = -16 / 9
            weights[3:5] = 8 / 9 + sign * np.array([8 / 15, -8 / 15])
            q = float(weights @ means)
            err = sqrt(60 * weights**2 @ var) + 20 * float(np.max(abs(weights) * cap))
            edge = min(max(0.0, q - err), q + err)
            result[f"{name}_{sign:+d}Y"] = {
                "q": [q - err, q, q + err],
                "leading": [forecast(v) for v in [q - err, q, q + err]],
                "min_split": forecast(edge)["split_excess"],
            }
    # Independent prepared Y-axis sign counts with no tilt. A and C are
    # the two heralded starts. Keep these out of the forecast above.
    src = (p.ROOT / "clockpath/receipt.json").read_bytes()
    record = json.loads(src)
    assert record["registration"]["manifest"] == p.SHA
    n = record["N"]
    raw = 2 * np.array(record["reversal"]["plus_XYZ_from_AC"][1]) / n - 1
    err = sqrt(60 / n)
    result["raw_sign_sha256"] = sha256(src).hexdigest()
    result["opposite_Y_means"] = raw.tolist()
    for kind, mean in (("ray", raw[0]), ("mixture", raw.mean())):
        for sign in (1, -1):
            sample = result[f"{kind}_{sign:+d}Y"]
            interval = [(1 + sign * mean + j * err) ** 2 for j in (-1, 1)]
            sample["raw_sign_check"] = interval
            assert sample["q"][0] <= interval[1] and sample["q"][2] >= interval[0]
    return result


def jacobi(start, stop, strength, weyl=0.0):
    """Independent Jacobi integration in a common affine normalization.

    Scalar profile strength*t² and a traceless, rotating tidal control.
    These are optical equations along a ray, without a nonlinear bulk solution.
    """

    def rhs(t, column):
        a, b = column.reshape(2, 2, 2)
        tidal = weyl * np.array([[1, 2 * t], [2 * t, -1]])
        tidal -= 2 * (strength * t) ** 2 * np.eye(2)
        return np.stack([b, tidal @ a]).ravel()

    initial = np.vstack([np.zeros((2, 2)), np.eye(2)]).ravel()
    sol = solve_ivp(
        rhs, (start, stop), initial, method="DOP853", rtol=1e-12, atol=1e-14
    )
    assert sol.success
    x, v = sol.y[:, -1].reshape(2, 2, 2)
    return x, v


def simulated(strength, x=0.5, weyl=0, length=LENGTH, base=0.17):
    """Synthetic paired optical records. Order of events is O, M, P, Q."""
    t = np.array([0, x / 2, x, 1]) * length
    phi = strength * (t**2 + base)
    rates = [1, 0.96, 1.31, 1.72]
    angles = []
    for i, j in [(0, 1), (0, 2), (2, 3), (0, 3)]:
        z, _ = jacobi(t[i], t[j], strength, weyl)
        angles.append(np.linalg.det(z) / rates[i] ** 2)
    records = []
    for sign in [1, -1]:
        area = angles * np.exp(-sign * phi[[1, 2, 3, 3]] / 2)
        ratio = rates * np.exp(-sign * (phi - phi[0]) / 4)
        records.append((area, ratio))
    return records


def compare(records):
    """Only received screen areas per outgoing solid angle and clock ratios."""
    (a, n), (b, m) = records
    op_mid, op, pq, oq = (a * b) ** 0.25
    pq *= sqrt(n[2] * m[2])
    w = 2 * log(m[3] / n[3])
    interior = 2 * log((m[2] / m[1]) / (n[2] / n[1]))
    check = log(b[1] / a[1]) - log(b[0] / a[0])
    assert 0 < op_mid < op < oq
    return {
        "excess": float((op + pq) / oq - 1),
        "bound": float((1 - op / oq) * interior**2 / (2 * log(op / op_mid))),
        "interior_clock": interior,
        "interior_area": check,
        "w": w,
        "x": float(op / oq),
        "distance": float(oq),
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {"source": counts(), "optical_control": compare(simulated(0.4, weyl=0.7))},
            indent=2,
        )
    )
