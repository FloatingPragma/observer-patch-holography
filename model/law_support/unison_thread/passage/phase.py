"""Transfer a calibration from opening averages to held-out hand reports at seal."""

from decimal import Decimal, localcontext
from math import fsum, log
import json
import sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from ...unison_shuttle.cycles.paths import arrangements
from ..turnaround import forecast
from .. import confirm
from . import read, settle

HERE = settle.HERE
ROOT = HERE / "phase_view"
RIVALS = ("none", "other", "full")
ALL = (*RIVALS, "nominal")


def exposure(info, tape):
    mesh, _, _, u, v, x = arrangements(info, tape["lab"])
    gain = x - u
    steps, edges = gain.shape
    omit = {q: (u + v == 2 + q) & (gain != 0) for q in (-1, 1)}
    # Solve for potentials with one redundant reference home removed.
    d = coo_matrix(
        (
            np.tile([1.0, -1.0], edges),
            (mesh.pair.ravel(), np.repeat(np.arange(edges), 2)),
        ),
        shape=(mesh.n, edges),
    ).tocsr()[:-1]
    factor = splu((d @ d.T).tocsc())
    flux = np.vstack([gain, gain * omit[-1], gain * omit[1]])
    potentials = factor.solve(d @ flux.T)
    project = (d.T @ potentials).T
    if np.max(abs(d @ (flux - project).T)) > 1e-8:
        raise ArithmeticError("projection error")
    impulse = project.reshape(3, steps, edges)
    electric = impulse.cumsum(axis=1)
    signal = electric[0, :-1]
    centred = signal - signal.mean(axis=0)
    data = (tape["lo"][1:] + tape["hi"][1:]) / 2
    power = np.sum(centred**2)
    if not power > 0:
        raise ValueError("no calibration")
    g = float(np.sum(centred * (data - data.mean(axis=0))) / power)
    se = float(np.sqrt(3 / power))
    # A kick at close r first acts on a crossing in write r+1.
    phase = np.zeros_like(electric)
    phase[:, 1:] = (5 / 18) * electric[:, :-1].cumsum(axis=1)
    return g, se, phase, omit


def angles(row, phase):
    out = np.zeros(3)
    for t, e, i, j, _, _, c, _ in row["events"]:
        a, b, x = (c // p % 3 for p in (27, 9, 3))
        if (a + b) % 2 and a != x:
            out += (1 if i < j else -1) * phase[:, t - 1, e]
    return float(out[0]), float(out[1 if row["q"] > 0 else 2])


def hand(seq, j):
    v = forecast.field.RESET
    for _, gate, _ in seq:
        v = gate @ v
    a, b = v[0], (-1j if j % 2 else 1) * v[3]

    def p(phi):
        return float(abs(a * np.exp(1j * phi) + b) ** 2 / 2)

    return p


def predictions(info, tape, rows):
    g, se, phase, omit = exposure(info, tape)
    seqs = forecast.transforms(info, tape, rows)
    omits = {}
    for q in (-1, 1):
        targets = [r for r in rows if r["q"] == q]
        if targets:
            full = forecast.transforms(info, tape, targets, omit_edges=omit[-q])
            for row, seq in zip(targets, full, strict=True):
                omits[row["origin"]] = hand(seq, row["j"])(0)
    forecasts = []
    for row, seq in zip(rows, seqs, strict=True):
        total, opposite = angles(row, phase)
        p = hand(seq, row["j"])
        forecasts.append(
            dict(
                p=p((g - 1) * total),
                none=p(-total),
                other=p(-opposite),
                full=omits[row["origin"]],
                nominal=p(0),
            )
        )
    return g, se, forecasts


def blind(info, tape):
    from . import phase_check

    rows = read.select(info, tape["lab"])
    g, se, left = predictions(info, tape, rows)
    ref, err, right = phase_check.predictions(info, tape, rows)
    np.testing.assert_allclose([g, se], [ref, err], atol=1e-9, rtol=0)
    results = []
    for r, x, y in zip(rows, left, right, strict=True):
        error = max(abs(v - y[k]) for k, v in x.items())
        if not error <= read.PAD or not all(0 <= v <= 1 for v in x.values()):
            raise ArithmeticError("inconsistent probabilities")
        results.append(
            dict(
                **{k: r[k] for k in ("origin", "q", "t", "j", "ambiguous")},
                **x,
                error=error,
            )
        )
    return dict(
        gain=g, se=se, unit=abs(1 - g) <= 5 * se, positive=g > 5 * se, rows=results
    )


def evaluate():
    return {k: blind(*settle.read(k, ROOT, True)[:2]) for k in settle.cases(ROOT, True)}


def summarize(rows):
    if not rows:
        return {"n": 0}
    plus = sum(r["sign"] == 1 for r in rows)
    with localcontext() as ctx:
        ctx.prec = 50
        count = confirm.count_test(
            [Decimal.from_float(r["nominal"]) for r in rows], plus
        )
    return dict(
        n=len(rows),
        plus=plus,
        expected=fsum(r["p"] for r in rows),
        nominal=fsum(r["nominal"] for r in rows),
        tails=[count["low"], count["high"]],
        discrepancy=count["high"] < 0.005,
        max_error=max(r["error"] for r in rows),
        scores={k: fsum(r["scores"][k] for r in rows) for k in ALL},
    )


def score(data):
    for name, case in data.items():
        hands = settle.read(name, ROOT, True)[2]
        used = set()
        for r in case["rows"]:
            event = r["t"] - 1, r["j"]
            s = int(hands[event])
            if abs(s) != 1 or event in used:
                raise ValueError("invalid release")
            used.add(event)
            r["sign"] = s

            def chance(key):
                return r[key] if s == 1 else 1 - r[key]

            r["scores"] = {
                k: log((chance("p") - read.PAD) / (chance(k) + read.PAD)) for k in ALL
            }
    panels = {}
    for level in ("L3", "L2"):
        rows = [r for k, c in data.items() if k.startswith(level) for r in c["rows"]]
        main = summarize(rows)
        panels[level] = dict(
            primary=main,
            above={k: main["scores"][k] > log(600) for k in RIVALS},
            vacancy=summarize([r for r in rows if r["q"] < 0]),
            double=summarize([r for r in rows if r["q"] > 0]),
            unambiguous=summarize([r for r in rows if not r["ambiguous"]]),
        )
    return dict(
        view=settle.digest(ROOT / "hashes.json"),
        plan=settle.digest(HERE / "PHASE_PLAN.md"),
        panels=panels,
        starts={
            k: dict(
                **summarize(v["rows"]),
                **{n: v[n] for n in ("gain", "se", "unit", "positive")},
            )
            for k, v in data.items()
        },
        reports={k: v["rows"] for k, v in data.items()},
    )


if __name__ == "__main__":
    data = evaluate()
    if "--blind" not in sys.argv:
        data = score(data)
    print(json.dumps(data, indent=1, allow_nan=False))
