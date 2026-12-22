"""What reaches the two receivers in the charged return experiment?"""

import numpy as np
from pathlib import Path
import sys, json
from .charge import LAW, settings, WIDTH
from ..replay import delivered
from model.candidate_laws.unison import versions
from model.candidate_laws.unison_tally.meters import OPEN, OTHER, FROM_ZERO, require
from model.candidate_laws.chime import sphere, memory
from model.candidate_laws.unison_loom.connection import H, S
from ..wave import FINE

E = 0.5001 / FINE
Z = E * np.sqrt(2.0)


def read(info, table, name, arm):
    lab = table["lab"]
    rows, n, width = lab.shape
    require(width == 4 + n + WIDTH, "count")
    out = dict(available=False, rows=rows)
    if rows < 4:
        return out, {}
    near = np.array(info["neighbors"])
    here = np.arange(n)
    rev = np.array(
        [[info["neighbors"][j].index(i) for j in v] for i, v in enumerate(near)]
    )

    def once(k):
        a = lab[:, :, k]
        require(((a > 0).sum(axis=0) == 1).all(), "return")
        return a.max(axis=0).astype(np.int64)

    op = once(OPEN)
    gain = once(OTHER) - op
    require(min(gain) > 0, "watch")
    ret = lab[:, :, 4 : 4 + n].max(axis=0)
    require(
        (ret[here[:, None], near] == op[:, None] + 2 * gain[:, None]).all(), "near echo"
    )
    star = np.r_[0, near[0]]
    ref = lab[:, :, FROM_ZERO].max(axis=0)
    require(np.array_equal(ref[star], op[star] + gain[star] * [0, 1, 1, 1]), "origin")
    complete = bool(np.all(ret > 0))
    if complete:
        dist, missing = np.divmod(ret - op[:, None], 2 * gain[:, None])
        require(not missing.any() and (dist == dist.T).all(), "reciprocity")
        require(np.array_equal(ref - op, dist[0] * gain), "network")
    # Use the stamps to order each home's measurements, including the
    # closing comparison and the committed gains in its own report.
    stamp = lab[:, :, -WIDTH]
    require(((stamp == 0).sum(0) == 1).all(), "unmarked")
    row = stamp.argsort(axis=0)[1:]
    require(
        np.all(stamp[row, here] == op + gain * np.arange(rows - 1)[:, None]), "stamp"
    )
    data = lab[row, here, -WIDTH + 1 :] / FINE
    q = data[:, :, 0]
    c = data[:, :, 1:11] + 1j * data[:, :, 11:]
    mean = c[:, :, 0]
    sent = c[:, :, 1:4]
    before = c[:, :, 4:7]
    after = c[:, :, 7:10]
    require((before[1:] == after[:-1]).all(), "transport")
    require((after[:, near, rev] == after.conj()).all(), "phase orientation")
    require(np.max(abs(abs(after) - 1)) <= Z, "unit")
    initial = np.asarray(info["initial_loads"], int)
    codes = sphere._codes(info).reshape(n, rows, 3).transpose(1, 0, 2).astype(int)
    # The last partner that home met gives its final local load.
    final = codes[row, here, -1] // 3 % 3
    stock = final - initial
    power = q - (initial - 1) ** 2
    # Flux from the measured sent powers only.
    incoming = sent[:, near, rev]
    current = (abs(incoming) ** 2 - abs(sent) ** 2) / 5
    current_err = (2 * Z * (abs(incoming) + abs(sent)) + 2 * Z**2) / 5
    take = here if complete else np.array([0])
    diff = q[1:, take] - q[:-1, take]
    require(
        (
            abs(diff - current[1:, take].sum(2)) <= 2 * E + current_err[1:, take].sum(2)
        ).all(),
        "flux",
    )
    # The electric change of frame predicts a unit circle comparison.
    ratio = after * before.conj()
    phase = ratio[:, take].prod(2)
    # U transports from lower to upper. The lower home receives U*.
    base = np.exp(-1j * H * stock[:, take])
    active = base * np.exp(-1j * H * power[:, take])
    tol = (1 + Z) ** 6 - 1 + H * E + 1e-10
    true, other = (base, active) if arm == "mute" else (active, base)
    require(np.max(abs(true - phase)) <= tol, "electric prediction")
    # t's measured AFTER phase and neighbor means predict t+1.
    # The ratio turns the previous outgoing value back to this frame.
    target = mean[2:, 0]
    previous = mean[:-2, 0]
    x = mean[1:-1, 0]
    w = after[1:-1, 0]
    peer = mean[1:-1, near[0]]
    f = sent[1:-1, 0]
    change = ratio[1:-1, 0] - 1
    extra = (change * f).sum(1) / 5
    partial = 2 * (w * peer).sum(1) / 5 - previous
    b = (target - partial + extra) * 5 / 4
    # Error for b = cos(theta) x.
    mix = Z * (abs(w) + abs(peer)) + Z * Z
    corr = (2 * Z + Z * Z) * (abs(f) + Z) + Z * abs(change)
    uncertainty = 1.25 * (2 * Z + 0.4 * mix.sum(1) + 0.2 * corr.sum(1)) + Z + 1e-10
    fixed = np.cos(versions.THETA if name == "spindle" else 0)
    require((abs(b - fixed * x) <= uncertainty).all(), "wave equation")
    use = np.flatnonzero(abs(x) > 0.001)
    if len(use):
        j = use[0]
        centre = (b[j] / x[j]).real
        radius = uncertainty[j] / abs(x[j])
        lo, hi = centre - radius, centre + radius
        require(lo <= fixed <= hi, "local gap")
        future = slice(j + 1, None)
        bound = uncertainty[future] + radius * abs(x[future])
        require(np.all(abs(b[future] - centre * x[future]) <= bound), "forecast")
        out.update(
            local=np.arccos(np.clip((3 + 2 * np.array([hi, lo])) / 5, -1, 1)).tolist(),
            held=int(len(x) - j - 1),
            calibration=int(j + 1),
            no_turn=int((abs(b[future] - x[future]) > uncertainty[future]).sum()),
            static=int(
                (
                    abs((target[future] - partial[future]) * 1.25 - fixed * x[future])
                    > uncertainty[future]
                ).sum()
            ),
        )
    out.update(
        available=True,
        joint=complete,
        circular=int(phase.size),
        excluded=int((abs(other - phase) > tol).sum()),
        charge_tests=int(diff.size),
    )
    if complete:
        # Project the original noisy meter, counted once per shared link.
        slots = memory.chart(info)[2]
        i, k = np.where(here[:, None] < near)
        j = near[i, k]
        require(np.array_equal(row[:, i], row[:, j]), "meter correspondence")
        close = table["close"][row[:, i], slots[i, k]]
        d = power[:, i] - power[:, j]
        value = (d * close).sum() - (power * stock).sum()
        norm = (power * power).sum()
        sigma = np.sqrt((d * d).sum() / S)
        if norm > 0:
            out.update(
                beta=float(value / norm),
                sem=float(sigma / norm),
                low=float((value - 4 * sigma) / norm - E * np.abs(power).sum() / norm),
                high=float((value + 4 * sigma) / norm + E * np.abs(power).sum() / norm),
            )
    # Separation of data. At time t, read only the prior sent complex
    # comparisons, arriving phase standards and the present scalar mean.
    # Withhold the following three outgoing quadratures, local power,
    # phase changes and every closing meter from the predictor.
    if complete:
        f = 2 * mean[:-1, :, None] - before[:-1] * incoming[:-1]
        df = 2 * Z + Z * (abs(before[:-1]) + abs(incoming[:-1])) + Z * Z
        require(np.all(abs(f - sent[1:]) <= df + Z), "outgoing prediction")
        intensity = abs(f) ** 2 / 5
        dint = (2 * abs(f) + df) * df / 5
        predicted = q[:-1] + (intensity[:, near, rev] - intensity).sum(2)
        dp = E + (dint[:, near, rev] + dint).sum(2)
        require(np.all(abs(predicted - q[1:]) <= dp + E), "next power")
        # Independent next circular prediction conditional only on the next
        # ternary balance. No future measured current or phase goes in.
        source = predicted - (initial - 1) ** 2
        if arm == "mute":
            circle = base[1:]
        else:
            circle = base[1:] * np.exp(-1j * H * source)
        require(
            np.all(abs(phase[1:] - circle) <= tol + H * dp), "next electric prediction"
        )
        out["power_forecasts"] = int(predicted.size)
        out["frozen_misses"] = int((abs(q[1:] - q[:-1]) > 2 * E).sum())
        # Control. Keep all five actual incoming powers but erase
        # relative phases before the local reflection. For port j the
        # incoherent mean is (9 P_j + 4 sum_{k != j} P_k)/25.
        erased = (5 * abs(incoming[:-1]) ** 2 / 5 + 4 * q[:-1, :, None]) / 25
        der = (5 / 5 * (2 * abs(incoming[:-1]) + Z) * Z + 4 * E) / 25
        inco = q[:-1] + (erased[:, near, rev] - erased).sum(2)
        uncertainty = E + (der[:, near, rev] + der).sum(2)
        out["mean_misses"] = int((abs(inco - q[1:]) > uncertainty + E).sum())
        # A stronger independent comparison projects the first and all
        # following native noisy closings on the distinction in predicted
        # powers, not on the following observations of power.
        i, k = np.where(here[:, None] < near)
        j = near[i, k]
        slots = memory.chart(info)[2]
        close = table["close"][row[1:, i], slots[i, k]]
        for label, alt in (
            [("current", np.zeros_like(source))]
            if arm == "mute"
            else [
                ("current", np.zeros_like(source)),
                ("erase", inco - (initial - 1) ** 2),
            ]
        ):
            d = source - alt
            z = d[:, i] - d[:, j]
            value = (z * close).sum() - (d * (stock[1:] + alt)).sum()
            norm = (d * d).sum()
            sigma = np.sqrt((z * z).sum() / S)
            if norm > 0:
                centre = value / norm
                width = (4 * sigma + (abs(d) * (dp + uncertainty)).sum()) / norm
                out[label] = [
                    float(centre),
                    float(centre - width),
                    float(centre + width),
                ]
    return out, dict(charge=q[:, take], phase=phase, stock=stock[:, take])


def run(root, panel):
    scores = {}
    for name, key, spec, a, b in delivered(root, LAW, settings(panel), read):
        if spec["arm"] == "linked":
            ref = b
        elif b:
            require(np.array_equal(ref["stock"], b["stock"]), "changed ternary input")
            a["changes"] = int((abs(ref["charge"] - b["charge"]) > 2 * E).sum())
            a["field_changes"] = int((abs(ref["phase"] - b["phase"]) > 13 * Z).sum())
        scores[name + "_" + key] = a
        print(name, key, a, flush=True)
    (root / "result.json").write_text(
        json.dumps(scores, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    run(Path(sys.argv[2]), sys.argv[1])
