"""No twin. Score conditional forecasts of hidden noisy measurements."""

from pathlib import Path
import json
from typing import NamedTuple

import numpy as np

from ....unison_loom import reader
from ....unison_reply import packet, front
from ..refinement import ordinary, read
from . import held, response, schedule

OUT = Path(__file__).with_suffix(".json")
V = 12


class Field(NamedTuple):
    mesh: reader.Layout
    opening: np.ndarray
    gains: np.ndarray


def prepare(info, first, visits):
    mesh = reader.layout(info)
    words = read.words(info)[: len(visits)]
    return Field(mesh, first, front._gains(mesh, words, visits))


def local(data, delay, t, v=V):
    """Predicted mean at t=write-1 with no access to a later input."""
    state = ordinary.entrance(data, delay <= t)
    for j in range(1, t + 1):
        allowed = delay <= t - j
        gain = np.where(allowed, data.gains[j - 1], 0)
        state = ordinary.step(data.mesh, state, gain)
    return reader.loops_and_gradient(data.mesh, state[0])[0][v]


def parallel(data):
    """Same recurrence for every vertex, evaluating the common layers once."""
    state = ordinary.entrance(data, np.ones(len(data.mesh.pair), bool))
    result = []
    for j in range(len(data.gains) + 1):
        result.append(reader.loops_and_gradient(data.mesh, state[0])[0])
        if j < len(data.gains):
            state = ordinary.step(data.mesh, state, data.gains[j])
    return np.asarray(result)


def predict(info, first, earlier):
    if V not in info["faces"][8]:
        raise ValueError("face")
    _, bins = response.shell(info)
    lag = bins[:, V]
    data = prepare(info, first, earlier)
    quiet = data._replace(gains=np.zeros_like(data.gains))
    global_mean = parallel(data)
    no_gain = parallel(quiet)
    n = len(earlier) + 1
    main = np.array([local(data, lag, t) for t in range(n)])
    slow = np.array([local(data, lag + (lag > 0), t) for t in range(n)])
    error = float(abs(main - global_mean[:, V]).max())
    if error > 1e-10:
        raise ValueError("aperture")
    return (
        dict(mean=main, no_current=no_gain[:, V], delay=slow),
        dict(mean=global_mean, no_current=no_gain),
        error,
    )


def score(samples):
    y = samples["samples"]
    pred = samples["mean"]
    z = (y - pred) / np.sqrt(3)
    against = {**samples, "zero": np.zeros_like(pred)}
    diff = {}
    for k, alt in against.items():
        if k in ("mean", "samples"):
            continue
        gap = pred - alt
        diff[k] = dict(
            nats=float(np.sum(gap * (2 * y - pred - alt)) / 6),
            expected_if_mean=float(np.sum(gap**2) / 6),
        )
    return dict(
        values=y.size,
        z_mean=float(z.mean()),
        z_rms=float(np.sqrt((z * z).mean())),
        inside_95=int(np.sum(abs(z) <= 1.959963984540054)),
        against=diff,
    )


def panel(seed, info, tape):
    first = np.stack([tape[k][0] for k in ("lo", "hi")])
    forecast, all_sites, error = predict(info, first, tape["lab"][:-1])
    # Reveal the reserved channels after forecasts.
    forecast["samples"] = tape["rate"][:, V]
    all_sites["samples"] = tape["rate"]
    lengths, slot = schedule.sites(info)
    budgets = [schedule.solve(lengths, slot, q)["budget"] for q in tape["lab"]]
    return (
        dict(
            seed=seed,
            writes=len(budgets),
            active=score(forecast),
            survey=score(all_sites),
            mask_error=error,
            budgets=budgets,
            local={k: v.tolist() for k, v in forecast.items()},
        ),
        forecast,
        all_sites,
    )


def report():
    panels = [panel(key[0], i, t) for key, (i, t, _) in held.load()]

    def join(idx):
        return score(
            {k: np.concatenate([r[idx][k] for r in panels]) for k in panels[0][idx]}
        )

    terms = [r[0] for r in panels]
    budgets = np.array([q for r in terms for q in r["budgets"]])
    return dict(
        receipt=packet.digest(held.paths("held")[0]),
        active=join(1),
        survey=join(2),
        max_budget=float(budgets.max()),
        fits=int((budgets <= response.LIGHT / (1 + response.EPS)).sum()),
        rows=terms,
    )


if __name__ == "__main__":
    summary = report()
    OUT.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print({k: v for k, v in summary.items() if k != "rows"})
    for r in summary["rows"]:
        print(
            r["seed"],
            r["writes"],
            [round(c["nats"], 3) for c in r["active"]["against"].values()],
            r["mask_error"],
        )
