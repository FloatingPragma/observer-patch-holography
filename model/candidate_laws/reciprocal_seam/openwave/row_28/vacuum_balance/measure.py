"""Can an equilibrium bath give the two recorded pair probabilities?

Replay from RER with its sibling Collider checkout. Every tap reads a fresh
replica. All outputs are Born probabilities, with no sampling or inferred
laboratory precision.
"""

import argparse
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from mpmath import mp
import numpy as np

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
LDC = HERE.parents[6] / "large-defect-collider"
SEED = 2026120113
FINE = "1e-25"
M = 8


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def load(folder, name):
    spec = spec_from_file_location("pair_field_" + name, folder / (name + ".py"))
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def chart_and_pairs(ldc):
    lib = ldc / "science/pair_field"
    ch = load(lib, "chart")
    manifest = RUNS / "manifest.json"
    require(
        digest(manifest)
        == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a",
        "manifest",
    )
    release = json.loads(manifest.read_text())
    item = next(x for x in release["runs"] if x["level"] == 1 and x["seed"] == SEED)
    raw = RUNS / item["archive"]
    require(digest(raw) == item["archive_sha256"], "archive")
    with TemporaryDirectory() as work:
        wires = ch.load_wiring(1, work)  # runs export_pairs.mjs and strict kernel
    chart = ch.build_chart(wires)
    pairs = ch.strict_pairs(wires, chart)
    with np.load(raw, allow_pickle=False) as data:
        rows = data["primary_rows"]
        np.testing.assert_array_equal(chart.peers, data["neighbors"])
        np.testing.assert_array_equal(chart.back, data["reverse"])
        np.testing.assert_array_equal(chart.enrolled, (rows[:, 4:7] >> 4) != 3)
        rank = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
        require(np.sum(rows[:, 4:7] >> 4 == 1) == 2 * len(pairs) == 6, "strict census")
        for pair in pairs:
            for owner, slot, load0 in zip(pair["owners"], pair["slots"], pair["loads"]):
                word = int(rows[owner, 4 + slot])
                require(word >> 4 == 1 and word & 3 == load0, "strict word")
                require(rank[owner, slot] == pair["rank"], "rank")
            require(min(pair["tips"]) >= 11, "clock reach")
    evidence = {
        "release": release["release"],
        "manifest_sha256": digest(manifest),
        "level": 1,
        "seed": SEED,
        "archive_sha256": digest(raw),
        "design_sha256": digest(HERE / "DESIGN.md"),
        "collider_sha256": {
            str(p.relative_to(ldc)): digest(p)
            for p in [
                lib / "chart.py",
                lib / "model.py",
                lib / "export_pairs.mjs",
                ldc / "docs/LSS/engine/lss.wasm",
            ]
        },
    }
    return chart, pairs, load(lib, "model"), evidence


def window(x):
    """This square has Fourier degree 8. Only lags through 8 enter."""
    s = mp.sin((x - mp.pi / 6) / 2) / mp.sin(mp.pi / 12)
    for _ in range(3):
        s = 2 * s * s - 1
    return s * s


def fourier():
    period = 2 * M + 1
    xs = [2 * mp.pi * j / period for j in range(period)]
    return {
        k: sum(window(x) * mp.exp(1j * k * x) for x in xs) / period
        for k in range(-M, M + 1)
    }


def report(z, coeff, error):
    """Record-only decoder. Input consists of two hit frequencies per lag."""
    if len(z) < M + 2:
        raise ValueError("two settings through appointment nine required")
    z = [mp.mpc(2 * mp.mpf(p) - 1, 2 * mp.mpf(q) - 1) for p, q in z[: M + 2]]
    vmin = min(map(abs, z))
    if vmin <= 6 * error:
        return {"decision": "inconclusive"}
    # log z = -Gamma + i Theta. Conjugation through zero removes
    # the unknown linear phase before taking the weighted sum.
    logs = list(map(mp.log, z))
    logs = [logs[1].conjugate()] + logs
    f = []
    err = 24 * error / vmin
    for n in range(M + 1):
        diff = logs[n + 2] - 2 * logs[n + 1] + logs[n]
        d = mp.arg(mp.exp(1j * diff.imag))
        require(abs(d) + err < mp.pi, "phase wrap")
        f.append(mp.mpc(-diff.real, d))
    out = sum(coeff[k] * (f[k] if k >= 0 else f[-k].conjugate()) for k in coeff)
    require(abs(out.imag) < mp.mpf("1e-32"), "complex filter")
    s = out.real
    c0, c1 = f[0].real, f[1].real
    require(c0 + err < mp.pi, "phase ambiguity")
    se = err * sum(map(abs, coeff.values()))
    bound = 20 * (mp.mpf(24) / 25 * c0 - c1)
    verdict = "inconclusive"
    if s + se < bound - 40 * err:
        verdict = "excludes beta <= 21"
    elif s - se > c0 + err:
        verdict = "excludes ground"
    return dict(
        decision=verdict,
        C0=c0,
        C1=c1,
        S=s,
        thermal_floor=bound,
        S_error=se,
        lag_error=err,
        min_contrast=vmin,
    )


def spectrum(chart, pairs):
    """Recompute the weighted step at high precision for the cancellation in S."""
    C = mp.matrix(chart.C.toarray().astype(int).tolist())
    root = mp.diag([mp.sqrt(mp.mpf(6) / int(x)) for x in chart.corners])
    v, u = mp.eigsy(root * C.T * C * root)
    require(abs(v[0]) < mp.mpf("1e-54") and v[1] > 0, "uniform mode")
    kicks = [
        [root[k, k] * C[p["seam"], k] * int(p["displacement"]) for k in range(chart.F)]
        for p in pairs
    ]
    return list(v)[1:], [(u.T * mp.matrix(d))[1:, 0] for d in kicks]


def show(x, digits=12):
    return mp.nstr(x, digits)


def acquire(chart, pairs, md, eig, kicks, index, h, beta, coeff):
    """Instrument histories conditional on measured spectator word choices."""
    tick = range(12)
    kappa = 18
    c = kicks[index]
    angle = [2 * mp.asin(h * mp.sqrt(w) / 2) for w in eig]
    require(max(angle) <= mp.pi / 3, "positive band")
    omega = [mp.sqrt(w * (1 - h * h * w / 4)) for w in eig]
    g = [v * v / (2 * kappa * w * f) for v, w, f in zip(c, eig, omega)]
    rate = h * (9 - sum(v * v / w for v, w in zip(c, eig))) / (2 * kappa)
    t = [mp.coth(beta * x / 2) if beta else 1 for x in angle]
    gamma = [
        sum(a * b * (1 - mp.cos(n * x)) for a, b, x in zip(g, t, angle)) for n in tick
    ]
    phase = [n * rate + sum(a * mp.sin(n * x) for a, x in zip(g, angle)) for n in tick]
    peers = [j for j in range(len(pairs)) if j != index]
    shifts = []
    for j in peers:
        w = [a * b / v for a, b, v in zip(c, kicks[j], eig)]
        shifts.append(
            [
                sum(z * (mp.sin(n * x) / f - h * n) for z, x, f in zip(w, angle, omega))
                / kappa
                for n in tick
            ]
        )
    banks = {}
    for a, b in product((0, 1), repeat=2):
        z = [
            mp.exp(-gamma[n] + 1j * (phase[n] + a * shifts[0][n] + b * shifts[1][n]))
            for n in tick
        ]
        banks[str(a) + str(b)] = [
            [show((1 + v.real) / 2, 42), show((1 + v.imag) / 2, 42)] for v in z
        ]
    fine = report(banks["00"], coeff, mp.mpf(FINE))
    coarse = report(banks["00"], coeff, mp.mpf("1e-8"))
    reverse = report([(p, 1 - mp.mpf(q)) for p, q in banks["00"]], coeff, mp.mpf(FINE))
    # Independent of the decoder, evaluate the functional as a positive
    # sum over modes. This route uses the simulated modes only for audit.
    direct = sum(
        a * (1 - mp.cos(x)) * ((b + 1) * window(x) + (b - 1) * window(-x))
        for a, b, x in zip(g, t, angle)
    )
    require(abs(direct - fine["S"]) < mp.mpf("1e-22"), "spectral identity")
    require(reverse["decision"] == "excludes ground", "reversed quadrature")
    if beta:
        require(
            fine["S"] >= fine["thermal_floor"]
            and fine["decision"] == "excludes ground",
            "thermal control",
        )
    else:
        require(fine["S"] <= fine["C0"], "ground bound")
    # Direct Collider displacement and phase, including spectator words.
    f = md.Field(chart, h=float(h))
    D = np.column_stack([f.kick(p["seam"], p["displacement"]) for p in pairs])
    d = D[:, index]
    sh = f.shares(D)
    _, p = f.series(f.weights(sh["c"][:, index]), tick)
    th = (np.arange(12) * float(h) * sh["dG2"][index] / 2 + p) / kappa
    scale = 1 / np.tanh(float(beta) * f.phi / 2) if beta else 1
    G, _ = f.series(scale * f.weights(sh["c"][:, index]), tick)
    if not beta:
        log_abs, arg = f.gram(d, 11)
        np.testing.assert_allclose(-log_abs, G[1:], rtol=0, atol=1e-11)
        np.testing.assert_allclose(-arg, p[1:], rtol=0, atol=1e-11)
    for label, readings in banks.items():
        total = th.copy()
        for bit, j in zip(label, peers):
            if bit == "1":
                _, cross = f.series(
                    f.cross_weights(sh["c"][:, index], sh["c"][:, j]), tick
                )
                total += (
                    np.arange(12) * float(h) * (sh["DG"][:, index] @ sh["DG"][:, j])
                    + 2 * cross
                ) / kappa
        calc = np.column_stack(
            [md.hit(np.exp(-G / kappa), total, turn) for turn in (0, np.pi / 2)]
        )
        np.testing.assert_allclose(calc, np.array(readings, float), rtol=0, atol=1e-11)
    return dict(
        fine={k: show(v) if k != "decision" else v for k, v in fine.items()},
        coarse=coarse["decision"],
        reversed_quadrature=reverse["decision"],
        spectator_order=peers,
        hit_probabilities=banks,
    )


def run(ldc):
    chart, pairs, md, out = chart_and_pairs(ldc)
    with mp.workdps(72):
        coeff = fourier()
        w, c = spectrum(chart, pairs)
        beta = mp.sqrt(80 * mp.pi * mp.mpf("1.6309682414"))
        out.update(
            beta_control=show(beta),
            endpoints=[
                show(window(-x) / (1 + mp.exp(21 * x))) for x in [mp.pi / 12, mp.pi / 3]
            ],
            coefficient_norm=show(sum(map(abs, coeff.values()))),
            probability_error=FINE,
            spectator_probability="1/4",
            taps=list(range(12)),
            marked=report([("0.5", "0.5")] * 12, coeff, mp.mpf(FINE)),
            pairs=[],
        )
        require(min(map(float, out["endpoints"])) > 10 and beta < 21, "band bounds")
        for i, p in enumerate(pairs):
            row = dict(p)
            for name, den, temp in [
                ("registered", 3, None),
                ("thermal", 3, beta),
                ("step_quarter", 4, None),
            ]:
                row[name] = acquire(
                    chart, pairs, md, w, c, i, 1 / mp.mpf(den), temp, coeff
                )
            require(
                row["registered"]["fine"]["decision"] == "excludes beta <= 21",
                "thermal alternative survived",
            )

            def bank(key):
                return np.array(row[key]["hit_probabilities"]["00"], float)

            row["max_probability_change_thermal"] = (
                f"{np.max(abs(bank('registered') - bank('thermal'))):.9g}"
            )
            out["pairs"].append(row)
    return json.loads(json.dumps(out, default=int))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ldc", type=Path, default=LDC)
    p.add_argument("--write", action="store_true", help="create the initial record")
    opts = p.parse_args()
    result = run(opts.ldc)
    dst = HERE / "readings.json"
    if opts.write:
        with dst.open("x") as file:
            json.dump(result, file, indent=2)
            file.write("\n")
    else:
        require(result == json.loads(dst.read_text()), "saved results differ")
    for row in result["pairs"]:
        print(row["owners"], row["registered"]["fine"])
