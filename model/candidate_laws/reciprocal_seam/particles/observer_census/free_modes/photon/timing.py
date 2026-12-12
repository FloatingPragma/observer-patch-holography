"""Synthesize a recorded orthogonal packet using only the rank-49 source loop."""

import json
from pathlib import Path
from math import sqrt, exp
import numpy as np
from scipy.stats import beta
from matched import panel, need, load_chart, signed_incidence, ACTION
from camera import PAIR
from same_lines import phases

HERE = Path(__file__).parent
N = 2**27
SEED = 1557806857
T = 9 * np.arange(512)


def run():
    setup, _, _, early, labels, _, K, active, j = panel()
    chart, edges, faces, source = load_chart()
    old = json.loads((HERE / "same_lines.json").read_text())
    ids = old["faces"]
    need(
        old["manifest"] == setup["manifest_sha256"] and ids[j] == source == 67,
        "Calibration",
    )
    k, V = np.linalg.eigh(K)
    nu = np.sqrt(k - k * k / 36)
    U = V * ((nu - 1j * k / 6) / np.sqrt(36 * nu))
    step = np.exp(-2j * np.arcsin(np.sqrt(k) / 6))
    z = 3 * U[j]
    m = np.vdot(z, z).real
    f = z / sqrt(m)
    g, _, _ = phases(f, old["groups"])
    need(
        np.linalg.norm(z * step**13 - early) < 1e-11
        and np.linalg.norm(3 * U.T @ (np.array(old["weights"]) @ np.array([1, 1j])) - g)
        < 1e-11,
        "Prior packet",
    )
    lines = abs(f) > 1e-10
    need(lines.sum() == 100 and min(abs(f[lines])) > 1e-5, "Support")
    Vtime = step[lines, None] ** T
    c = np.linalg.lstsq(Vtime, g[lines] / z[lines], rcond=None)[0]
    Z = z * step ** T[:, None]
    need(
        np.linalg.norm(Z.T @ c - g) < 1e-10 and abs(np.vdot(f, g)) < 1e-11, "Synthesis"
    )
    A = Z.conj() @ Z.T
    D = np.vdot(c, np.sinh(A) @ c).real
    L = abs(c).sum() * exp(m / 2)
    selection = D / L**2
    single = 1 / D
    need(0.98 < single <= 1, "Selection")
    marked = (abs(c) ** 2) @ (abs(Z.conj() @ g) ** 2 / m) / (abs(c) @ abs(c))
    need(marked < 0.1, "Retained time")
    # If no temporal alternative is jointly selected, trace out the sender.
    inc = signed_incidence(faces)
    seam = np.array([dict(inc[PAIR]).get(i, 0) for i in ids])
    meter = (seam @ V) * np.sqrt(ACTION / (2 * nu))
    pre = 2 * ((Z / step) @ meter).real / np.linalg.norm(meter)
    pre[0] = 0
    base = exp(-(1.4**2) / 2)
    rates = dict(
        selection=selection,
        blank=(1 + base) / 2,
        pre=(1 + base * (abs(c) @ np.cos(1.4 * pre)) / abs(c).sum()) / 2,
    )
    # The reference branch waits until the final appointment.
    rim = U[[ids.index(i) for i in (75, 72)]]
    need(
        set([75, 72]) <= set(labels) and len(set(faces[75]) & set(faces[72])) == 2,
        "Receiver pair",
    )
    s = np.linalg.norm(rim, axis=1) ** 2
    cost = sum(4 / 3 * np.exp(s / 2) + np.exp(2 * s) / 6)
    settings = {}
    for t in [13, 49]:
        for name, M, b, d in [
            ("home", z[None, :], np.ones(1), np.sinh(m)),
            ("timed", Z, c, D),
        ]:
            key = name + str(t)
            h = rim.conj() @ (M * step**t).T
            u = (4 / 3 * np.sinh(h) - np.sinh(2 * h) / 6) @ b / sqrt(d)
            v = h @ b / sqrt(d)
            settings[key] = dict(
                odd_phase=float(np.angle(u[1] / u[0])),
                single_phase=float(np.angle(v[1] / v[0])),
            )
            for suffix, phase in zip(("x", "X", "y", "Y"), (1, -1, -1j, 1j)):
                rates[key + suffix] = abs(u[0] + phase * u[1]) ** 2 / cost**2
    rng = np.random.default_rng(SEED)
    eps = 0.01 / (2 * len(rates))
    records = {}
    for name, p in rates.items():
        clicks = int(rng.binomial(N, p))
        lo = beta.ppf(eps, clicks, N - clicks + 1)
        hi = beta.ppf(1 - eps, clicks + 1, N - clicks)
        need(lo < p < hi, "Binomial")
        records[name] = dict(clicks=clicks, interval=[lo, hi], prediction=p)
    for key in settings:

        def contrast(label):
            x, y = [records[key + a]["interval"] for a in (label, label.upper())]
            return [x[0] - y[1], x[1] - y[0]]

        angles = [np.arctan2(y, x) for y in contrast("y") for x in contrast("x")]
        need(max(contrast("y")) < 0, "Branch")
        settings[key]["interval"] = [min(angles), max(angles)]
    need(
        settings["timed13"]["interval"][0] > settings["home13"]["interval"][1]
        and settings["timed49"]["interval"][1] < settings["home49"]["interval"][0],
        "Phase discrimination",
    )
    need(
        records["pre"]["interval"][1] < records["blank"]["interval"][0], "Early record"
    )
    return dict(
        calibration=setup,
        receivers=[faces[i] for i in (75, 72)],
        seed=SEED,
        per_setting=N,
        opportunities=len(T),
        spacing=9,
        condition=float(np.linalg.cond(Vtime)),
        selection=selection,
        single=single,
        marked_target_given_one=marked,
        settings=settings,
        records=records,
        coefficients=[[x.real, x.imag] for x in c],
    )


if __name__ == "__main__":
    import sys

    r = run()
    p = HERE / "timing.json"
    if "--write" in sys.argv:
        p.write_text(json.dumps(r, indent=2) + "\n")
    else:
        x = json.loads(p.read_text())
        need(
            np.allclose(x["coefficients"], r["coefficients"], atol=1e-10, rtol=0),
            "Weights",
        )
        need(
            all(
                x["records"][key]["clicks"] == v["clicks"]
                and abs(x["records"][key]["prediction"] - v["prediction"]) < 1e-11
                for key, v in r["records"].items()
            ),
            "Detector",
        )
        need(x["calibration"] == json.loads(json.dumps(r["calibration"])), "Camera")
