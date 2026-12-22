"""A returning mark, a held-out opening and the next allocation."""

from collections import Counter
import math
import numpy as np
from scipy.special import log_ndtr, ndtr

from ...unison_loom import balance
from ..electric_response.records import Panel


def intervals(values, risk=0.001):
    """Normal mixture bound uniform in the number of completed writes."""
    n = values["norm"]
    if n == 0:
        return None
    v = 1 + values["variance"]
    half = math.sqrt(v * (math.log(v) - 2 * math.log(risk))) / n
    estimate = values["meter"] / n
    return estimate, estimate - half, estimate + half


def project(D, opening, charge, f):
    """The opening common mode is unused by this visit's allocation."""
    source = f @ D.T
    weights = source @ D
    norm = float(np.sum(source**2))
    meter = float(np.sum(weights * opening) - np.sum(source * (charge - source)))
    return dict(norm=norm, meter=meter, variance=float(3 * np.sum(weights**2)))


def tracks(info, tape, signs, *, skip=0):
    p = Panel(info, tape, signs)
    D, _, flow, q, _, _, opening, closing, z, B = balance.observations(
        info, tape, signs
    )
    np.testing.assert_array_equal(p.flux, flow)
    clear = p.undisturbed()
    clear[:skip] = False
    if np.any(clear & (p.winner[1:] != flow[:-1] + 2 * flow[1:])):
        raise ValueError("The previous mover has changed")
    x = opening[:-1] + flow[:-1] - z[:-1] @ B.T
    v = 3 * (1 + (13 / 25) * (B * B).sum(axis=1))
    score = x / v + closing[:-1] / 3
    # Hold the trajectory fixed and subtract its last unit from the two
    # inputs. These are rival forecasts, not interventions on the field.
    forecasts = {
        "paired": np.tanh(score),
        "fair": np.zeros_like(score),
        "closing_sign": np.sign(closing[:-1]),
        "skip_transfer": np.tanh(score - flow[:-1] / v),
        "without_unit": np.tanh(score - flow[:-1] * (1 / v + 1 / 3)),
        "reversed": np.tanh(score - 2 * flow[:-1] * (1 / v + 1 / 3)),
    }
    out = {}
    for tag, mark in (("vacancy", -1), ("double", 1)):
        mask = clear & (p.mark[:-1] == mark)
        f = flow[:-1] * mask
        hold = (flow[1:] == 0)[mask]
        probabilities = -f[mask] * forecasts["paired"][mask] / math.sqrt(3)
        logs = {
            name: float(
                log_ndtr(-p.winner[1:][mask] * shift[mask] / math.sqrt(3)).sum()
            )
            for name, shift in forecasts.items()
        }
        out[tag] = dict(
            n=int(mask.sum()),
            holds=int(hold.sum()),
            expected=float(ndtr(probabilities).sum()),
            **project(D, opening[1:], q[1:], f),
            **logs
        )
    return out


def summarise(rows, arms=("native", "sign", "pair")):
    for arm in arms:
        for tag in ("vacancy", "double"):
            total = Counter()
            for name, row in rows.items():
                if name.endswith("-" + arm):
                    total.update(row["returns"][tag])
            print(
                arm,
                tag,
                total["n"],
                total["holds"],
                round(total["expected"], 1),
                "gain",
                tuple(round(y, 4) for y in intervals(total) or ()),
                "log ratios",
                {
                    k: round(total["paired"] - total[k], 2)
                    for k in (
                        "fair",
                        "closing_sign",
                        "skip_transfer",
                        "without_unit",
                        "reversed",
                    )
                },
            )
