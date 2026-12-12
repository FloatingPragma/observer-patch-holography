"""Read the relative phase. No bridge probabilities, known ground or action constant."""

from hashlib import sha256
import json
from math import ceil, floor, pi
from pathlib import Path
import numpy as np

from ...row_04.charge_release.electric_count import count as ctr
from ..price_spectrum.design import WAITS, HOLD

HERE = Path(__file__).resolve().parent
FILES = (
    HERE / "records.json",
    HERE.parent / "price_spectrum/records.json",
    ctr.HERE / "readings.json",
)
require = ctr.require
CAL = 918
TURN = 1.5e-9
PRICE = 3e-10


def lift(turn, p, interval):
    lo, hi = interval
    require(0 < lo < hi < 1 and abs(p) > 0.4, "no resolving contrast")
    delta = (TURN + PRICE * hi) / (abs(p) - PRICE)
    require(delta < 1e-7, "precision")
    step = 2 * pi / abs(p)
    base = turn / p
    a = ceil((lo - base - delta) / step)
    b = floor((hi - base + delta) / step)
    require(a == b, "unresolved phase branch")
    return base + a * step, delta


def phases(bank, unit):
    z = (2 * np.asarray(bank["blanks"]) / unit - 1) @ np.array([1, 1j])
    floor_abs = float(np.min(abs(z)))
    require(0.85 < floor_abs and np.max(abs(z)) <= 1 + 1e-9, "unresolved fringe")
    require(np.max(abs(abs(z[:, 0]) - abs(z[:, 1]))) < 1e-9, "unmatched copies")
    rel = z[:, 1] / z[:, 0]
    return np.angle(rel / rel[0]), np.angle(rel[0]), floor_abs


def price(raw, q, ages):
    (bank,) = [b for b in raw["banks"] if b["q"] == q]
    rows = np.array(bank["counts"]) / raw["unit"]
    E, W = rows[0, 0, :2]
    scale = W / (2 * q * E + q * q)
    require(0 < scale and abs(W) > 0.001 and abs(2 * q * E + q * q) > 0.03, "meter")
    signs = (2 * np.array(raw["bits"])[:, 0] - 1) / 4
    diff = signs @ rows[:, :, :2]
    result = diff[:, 1] / (2 * scale)
    require(np.max(abs(result - q * diff[:, 0])) < PRICE, "price calibration")
    eps = 1e-12
    rel = (eps / abs(W) + 2 * abs(q) * eps / abs(2 * q * E + q * q)) / (
        1 - eps / abs(W)
    )
    require(np.max(abs(result)) * rel + (1 + rel) * eps / scale < PRICE, "price error")
    return np.array([result[raw["ages"].index(t)] for t in ages])


def estimate(r, raw, products):
    require(r["ages"] == sorted(set(WAITS + HOLD)), "clock")
    for key in ("release", "seed", "manifest_sha256"):
        require(r[key] == raw[key] == products[key], "run mismatch")
    require(
        r["visitor"] == raw["receiver"] and r["receiver"] == raw["pairs"][0], "seams"
    )
    ts = r["ages"]
    cal = ts.index(CAL)
    ix = [ts.index(t) for t in WAITS]
    p = {q: price(raw, q, ts) for q in (1, -3)}
    phi, W, U = ctr.calibrate(products["calibration"]["differences"])
    weights, _ = ctr.demix(phi)
    template = ctr.dual(W, weights, U)

    def moments(name):
        data = products["banks"][name]["moments"]["corrected"]["0"]
        return ctr.infer(template, np.asarray(data) / products["unit"])[:2]

    ang = np.outer(WAITS, phi)
    design = np.column_stack((np.ones(len(ix)), np.cos(ang), np.sin(ang)))
    require(np.linalg.cond(design) < 10, "coverage")

    def fit(y):
        coeff = np.linalg.solve(design, y[ix])
        return coeff[1:27] - 1j * coeff[27:]

    results = {}
    for name, bank in r["banks"].items():
        c, e = moments("registered" if name == "mixed" else name)
        interval = ctr.positive_interval(c, e)
        signals = {b["q"]: phases(b, r["unit"]) for b in bank}
        turn = signals[-3][0][cal]
        sigma, err = lift(turn, p[-3][cal], interval)
        summary = ctr.estimate(c, e, sigma)
        probes = []
        for q in (-3, 1):
            values, offset, floor_abs = signals[q]
            discrepancy = np.max(abs(values - sigma * p[q]))
            late = np.max(
                abs(values[ix] - sigma * price(raw, q, [t + 1 for t in WAITS]))
            )
            mode = fit(values) / fit(p[q])
            require(
                discrepancy < 1e-8 and np.max(abs(mode - sigma)) < 1e-7, "held phase"
            )
            probes.append(
                dict(
                    q=q,
                    visibility_floor=floor(floor_abs * 1e6) / 1e6,
                    first_phase=round(float(offset), 8),
                    max_phase_error=float(f"{discrepancy:.2g}"),
                    max_complex_line_error=float(f"{np.max(abs(mode - sigma)):.2g}"),
                    wrong_appointment_error=round(float(late), 7),
                )
            )
        results[name] = dict(
            phase=round(float(turn), 11),
            interval=[floor(interval[0] * 1e7) / 1e7, ceil(interval[1] * 1e7) / 1e7],
            scale=round(float(sigma), 12),
            error=ceil((err + 5e-13) * 1e10) / 1e10,
            packet_lower=summary["lower"],
            probes=probes,
        )
    return dict(
        manifest_sha256=r["manifest_sha256"],
        price_age=CAL,
        fringe_wait=CAL + 1,
        relative_price=round(float(p[-3][cal]), 11),
        appointments=len(ts),
        lines=len(phi),
        banks=results,
    )


def run():
    data = [path.read_bytes() for path in FILES]
    parsed = list(map(json.loads, data))
    for bank in parsed[-1]["banks"].values():
        bank.pop("blank")
    return dict(
        source_sha256=[sha256(x).hexdigest() for x in data], **estimate(*parsed)
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
