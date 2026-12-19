"""Do independent work readings cover the energy of the regular modes?"""

import json
import numpy as np
from scipy.stats import chi2, norm

from ...unison_loom import relativity as kg
from ..causal_clock import records
from . import drive, station


# Four one-sided work limits, six norm balls, two tails each on
# the initial trace and blank. Count the blank vector as one omnibus norm.
TAIL = 0.01 / (10 * station.COUNT + 4 * 28)
Z = norm.isf(TAIL)
H = kg.H
BRANCHES = {"principal": [0, 0], "one": [1, 1], "ball": [2, 3]}


def available(tape, gain, area):
    """Total opening potential, two net payment estimates, and their upper limits."""
    opening = (tape["lo"] + tape["hi"]) / 2
    C = tape["close"]
    T = tape["rate"][0]
    potential = (1 - (T[:, 0] + T[:, 2]) / 5) @ area
    error = Z * np.sqrt(6 / 25) * np.linalg.norm(area)
    ceiling = 2 * area.sum()
    low, high = max(0, potential - error), min(ceiling, potential + error)
    if high < low:
        raise ValueError("inconsistent opening energy")
    blank = opening[0] @ opening[0] / 3
    pblank = min(chi2.sf(blank, len(opening[0])), chi2.cdf(blank, len(opening[0])))
    if pblank < TAIL:
        raise ValueError("blank")
    weight = np.sum(gain**2, axis=1)
    sumw = weight.cumsum()
    first = (np.sum(gain * opening, axis=1) / 6 + weight / 12).cumsum()
    midpoint = (np.sum(gain * (opening + C), axis=1) / 12).cumsum()
    y = np.stack([first, midpoint])
    delta = Z * np.sqrt(np.outer([1 / 12, 1 / 24], sumw))
    # Take the more permissive of the two conventions at each cut.
    # Include the current write, exclude the unpaired final closing.
    upper = np.max(y + delta, axis=0)[:-1]
    lower = np.max(y - delta, axis=0)[:-1]
    return dict(
        opening=potential,
        half_width=error,
        ceiling=ceiling,
        blank_tail=pblank,
        transfers=int(sumw[-1]),
        first=first[-1],
        midpoint=midpoint[-1],
        payments=y[:, :-1],
        work_high=upper,
        cap=high + upper,
        floor=low + lower,
        generous=ceiling + upper,
    )


def components(tape, P, V, phase, k, alpha):
    """Simultaneous norm balls for the angular electric and two conjugate coordinates."""
    y = (tape["close"][:-1] + (tape["lo"][1:] + tape["hi"][1:]) / 2) @ P / 2
    loops = (2 * tape["rate"][1:, :, 1] - 3 * tape["rate"][1:, :, 3]) / 5
    G = loops @ V
    Z0 = (tape["lo"][0] - tape["hi"][0]) @ P / np.sqrt(12)
    whole = k * (Z0 + H * (np.cumsum(y, axis=0) - y / 2))
    direct = G - H * k * y / 2
    t = np.arange(1, len(y) + 1)
    groups = []
    for d in [1, 2]:
        b = kg.band(d)
        a = k[b].mean()
        scale = H * a
        rad = np.sqrt(chi2.isf(TAIL, 2 * d + 1))
        errors = (
            np.column_stack(
                [
                    np.full(len(t), np.sqrt(1.5)),
                    scale * np.sqrt(1.5 * (t - 0.75)),
                    np.full(len(t), np.sqrt(3 * max(alpha[b]) + 1.5 * scale**2 / 4)),
                ]
            )
            * rad
        )
        lengths = np.column_stack(
            [np.linalg.norm(x[:, b], axis=1) for x in (y, whole, direct)]
        )
        groups.append(
            (phase[b].mean(), scale, np.maximum(0, lengths - errors), lengths + errors)
        )
    return groups


def assess(groups, wallet, turns):
    lower, upper = 0, 0
    for (theta, hk, left, right), n in zip(groups, turns, strict=True):
        weights = (
            (theta + 2 * np.pi * n)
            / (12 * np.sin(theta))
            * np.array([1 - hk**2 / 4, 1, 1])
        )
        lower += weights * left**2
        upper += weights * right**2
    P, A, G = lower.T
    GU = upper[:, 2]
    budget = wallet["cap"]
    if budget.min() < 0:
        raise ArithmeticError("negative account")
    r = (np.sqrt(np.maximum(0, budget - P)) + np.sqrt(GU)) / (np.sqrt(A) + np.sqrt(GU))
    r = np.where(budget < P, -1.0, np.minimum(1.0, r))
    i = int((P + A - budget).argmax())
    j = int(r.argmin())
    return dict(
        index=i + 1,
        at_best=dict(
            P=P[i],
            accumulated=A[i],
            direct=G[i],
            cap=budget[i],
            payments=wallet["payments"][:, i].tolist(),
        ),
        lower_excess=float(max(P + A - budget)),
        generous_excess=float(max(P + A - wallet["generous"])),
        loop_excess=float(max(P + G - budget)),
        upper_share=r[j],
        share_index=j + 1,
        required_scale=float(max((P + A) / budget)),
    )


def read(info, tape):
    inst = kg.instrument(info)
    mesh = kg.layout(info)
    table = records.words(info, mesh)
    gain = table[:, :, 2] - table[:, :, 0]
    k = inst["k"][:8]
    phase = 2 * np.arcsin(H * k / 2)
    area = 6 / abs(inst["C"]).sum(axis=0)
    V = inst["V"][:, :8] * inst["sgn"][:, None]
    return available(tape, gain, area), components(
        tape, inst["P"][:, :8], V, phase, k, inst["alpha"][:8]
    )


def summarize(wallet, groups, v):
    out = {k: x for k, x in wallet.items() if np.isscalar(x)}
    out["first_upper"] = wallet["cap"][0]
    out["first_volume_ceiling"] = wallet["cap"][0] * 6 * (H / v) ** 2 / 4
    out["min_floor"] = float(min(wallet["floor"]))
    out.update({k: assess(groups, wallet, turns) for k, turns in BRANCHES.items()})
    return out


def run():
    results = json.loads((drive.HERE / "results.json").read_bytes())
    out = dict(pins=results["pins"], tail=TAIL, critical=Z, panels={})
    count = 0
    for panel, key, info, tape in drive.receipts():
        wallet, groups = read(info, tape)
        row = summarize(wallet, groups, results["scales"]["speed"])
        count += len(wallet["cap"])
        out["panels"].setdefault(panel, {})[key] = row
        print(
            key,
            *[round(row[k]["lower_excess"], 1) for k in BRANCHES],
            round(row["ball"]["upper_share"], 3),
            round(row["first_volume_ceiling"], 3),
            flush=True,
        )
    if count != station.COUNT:
        raise ArithmeticError("different comparison count")
    return out


if __name__ == "__main__":
    (drive.HERE / "work.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )
