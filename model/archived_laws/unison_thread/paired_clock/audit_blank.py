"""Reconstruct both blank clocks, then separately address the hand draw stream.

    python -m model.candidate_laws.unison_thread.paired_clock.audit_blank ../runs/thread-clock-161 ../runs/thread-clock-161-blank

The held pp predictions, observed active signs, dipole-independent full
cut and control preparations are read separately. No seed supplies a
clock forecast or enters the Poisson-binomial calibration check.
"""

import json
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np

from . import audit as a

HERE = a.HERE
END = a.END
digest = a.digest


def response(info, tape, words, layout, rows):
    # Recover the 13 triplet coefficients from 13 direct propagations.
    # At most twelve intervening turns give degree at most twelve. Sample
    # the entire unit circle for this interpolation only, with 1 and 0.8
    # checked separately. Only one scalar exponential acts on the doublet.
    n = rows[:, 5] - rows[:, 4]
    if max(n) > 12:
        raise ValueError("degree exceeds sample count")
    rates = np.r_[1.0, 0.8, 12 * np.arange(13) / 13]
    with patch.object(a, "RATES", rates):
        readings = a.direct(info, tape, words, layout)
    amps = np.stack([readings[t, h] for h, t in rows[:, [3, 5]]])
    c = np.column_stack([np.fft.ifft(amps[:, 2:, 0], axis=1), amps[:, 2, 1]])
    for i, r in enumerate(rates):
        np.testing.assert_allclose(amps[:, i], a.parts(c, n, r), rtol=0, atol=1e-11)
    return c, readings


def tail(p, y):
    # Coefficients of the product of probability generating functions.
    law = np.array([1.0], np.longdouble)
    for v in p.astype(np.longdouble):
        law = np.r_[law * (1 - v), 0] + np.r_[0, law * v]
    count = int(y.sum())
    return dict(
        total=len(p),
        positive=count,
        expect=float(p.sum()),
        count_tail=float(min(1.0, 2 * law[: count + 1].sum(), 2 * law[count:].sum())),
    )


def addresses(signs, rows):
    active = signs[:END] != 0
    pos = np.cumsum(active).reshape(active.shape) - 1
    idx = pos[rows[:, 5] - 1, rows[:, 3]]
    if len(np.unique(idx)) != len(rows):
        raise ValueError("repeated draw")
    return idx


def stream_check(level, rows, panels, odds):
    # A coding check after all odds and signs are specified. Compare
    # both archives to the *same* frozen pp forecast and same generator.
    original, blank = panels
    ix = addresses(original, rows)
    iy = addresses(blank, rows)
    np.testing.assert_array_equal(original[1:END] != 0, blank[1:END] != 0)
    count = 20 * 2**level
    if (
        np.any(ix - iy != count)
        or np.count_nonzero(original[0]) != count
        or np.any(blank[0])
    ):
        raise ValueError("unexpected address difference")
    uniform = np.random.default_rng([1610001 + 1000 * level, 638]).random(
        int(ix.max()) + 1
    )
    y = [x[rows[:, 5] - 1, rows[:, 3]] > 0 for x in panels]
    for arm, index in zip(y, (ix, iy), strict=True):
        np.testing.assert_array_equal(arm, uniform[index] < odds)
    return dict(
        first_write_reports_pp=count,
        first_write_reports_blank=0,
        pp_minus_blank_draw_index=count,
        common_draw_indices=len(np.intersect1d(ix, iy)),
        minimum_margin=float(min(np.min(abs(uniform[k] - odds)) for k in (ix, iy))),
        answers_changed=int(np.count_nonzero(y[0] != y[1])),
        unexplained_changes=0,
    )


def check(level, original, blank, reference, lock):
    key = f"L{level}-pp"
    pred = HERE / "forecast" / (key + ".npz")
    if digest(pred) != lock[key]["file"]:
        raise ValueError("changed forecasts")
    with np.load(pred) as frozen:
        rows, pp = frozen["rows"], frozen["coeff"]
    target = f"L{level}-blank"
    meta = reference["panels"][target]
    x = a.received(
        original,
        key,
        json.loads((original / "manifest.json").read_bytes())["cases"][key],
    )
    y = a.received(blank, target, reference["manifest"]["cases"][target])
    info, tape, signs = y
    mesh = a.reader.layout(info)
    classes, vacancy, initial, paths = a.configuration(level, "pp", mesh)
    np.testing.assert_array_equal(initial, x[0]["initial_loads"])
    np.testing.assert_array_equal(info["ballots"], x[0]["ballots"])
    initial[list(classes[0] | classes[1])] = 1
    words = a.sphere._codes(info).reshape(mesh.n, -1, 3).transpose(1, 0, 2).astype(int)
    np.testing.assert_array_equal(
        rows, a.observed(words, tape["lab"], paths, vacancy, initial)
    )
    np.testing.assert_array_equal(tape["lab"][:END], x[1]["lab"][:END])
    np.testing.assert_array_equal(tape["lo"] > tape["hi"], x[1]["lo"] > x[1]["hi"])
    custody = a.custody(level, classes, mesh, paths, vacancy, info, tape, words)
    lo, hi = mesh.pair.T
    # Exact pp cut from adjacent inside/outside membership. Blank has
    # no transfers on that first write. Check every later edge gain.
    z = np.zeros(mesh.n, int)
    z[list(classes[1])] = 1
    cross = (z[lo] - z[hi]) * (
        np.isin(lo, list(classes[0])) | np.isin(hi, list(classes[0]))
    )
    word_pp = (
        a.sphere._codes(x[0]).reshape(mesh.n, -1, 3).transpose(1, 0, 2).astype(int)
    )
    slots = (tape["lab"][:END, lo] == hi[None, :, None]).argmax(2)

    def gains(w):
        c = w[np.arange(END)[:, None], lo, slots]
        return c // 3 % 3 - c // 27

    q, g = gains(word_pp), gains(words)
    np.testing.assert_array_equal(q[0], cross)
    np.testing.assert_array_equal(g[0], 0)
    np.testing.assert_array_equal(q[1:], g[1:])
    if np.any(q[1:, cross != 0]):
        raise ValueError("cut touched")
    norm = np.linalg.norm(cross)
    if norm != np.sqrt(10 * 2**level):
        raise ValueError("incomplete cut")

    def projection(t):
        return float(
            ((t["lo"][1 : END + 1] + t["hi"][1 : END + 1]) / 2 @ cross / norm).mean()
        )

    np.testing.assert_allclose(
        [norm, norm**2 / 12, projection(x[1]), projection(tape)],
        [meta[k] for k in ("expected", "cost", "pp", "blank")],
        rtol=0,
        atol=1e-11,
    )
    c, readings = response(info, tape, words, mesh, rows)
    # Difference in amplitudes is bounded by the l1 coefficient norm
    # at every rate and every common extra relative block phase.
    diff = np.sum(abs(c - pp), axis=1)
    worst = float(max((2 + diff) * diff))
    if not np.isfinite(worst) or worst > a.PAD:
        raise ValueError("different response")
    n = rows[:, 5] - rows[:, 4]
    odds = abs(a.parts(pp, n, 1).sum(1)) ** 2
    actual = signs[rows[:, 5] - 1, rows[:, 3]]
    if "".join("+" if k == 1 else "-" for k in actual) != meta["signs"]:
        raise ValueError("different answers")
    clocks = {}
    for i, role in enumerate(("A", "M")):
        use = rows[:, 0] == i
        summary = tail(odds[use], actual[use] > 0)
        for k, value in summary.items():
            if abs(value - meta["clocks"][role][k]) > 1e-11:
                raise ValueError("wrong calibration")
        clocks[role] = summary
    replayed, gap, _ = a.signs_at(level, signs, words, readings, rows)
    checked = stream_check(level, rows, (x[2], signs), odds)
    if checked["answers_changed"] != meta["changed"]:
        raise ValueError("different comparison")
    return dict(
        writes=info["passes"],
        answers=len(rows),
        uniform_probability_bound=worst,
        blank_active_draws=replayed,
        minimum_active_margin=gap,
        stream=checked,
        clocks=clocks,
        custody=custody,
    )


def report(original, blank):
    reference = json.loads((HERE / "blank.json").read_bytes())
    off = json.loads((blank / "manifest.json").read_bytes())
    code = HERE / "forecast" / "lock.json"
    lock = json.loads(code.read_bytes())
    if (
        off != reference["manifest"]
        or digest(original / "manifest.json") != lock["manifest"]
        or off["extension"] != digest(HERE / "BLANK_PLAN.md")
        or off["forecast"] != digest(code)
        or off["plan"] != digest(HERE / "PLAN.md")
        or off["kernel"] != a.run.KERNEL_HASH
        or off["collider"] != a.run.booking.KERNEL
    ):
        raise ValueError("wrong panel")
    return dict(
        blank_sha256=digest(HERE / "blank.json"),
        pp_forecast_sha256=digest(code),
        blank_manifest=digest(blank / "manifest.json"),
        panels={
            f"L{k}-blank": check(k, original, blank, reference, lock["cases"])
            for k in (2, 3)
        },
    )


if __name__ == "__main__":
    print(json.dumps(report(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
