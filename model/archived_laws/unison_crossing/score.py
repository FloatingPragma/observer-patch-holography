"""A zero-current calibration, held field reversals, and an independent repeat."""

import numpy as np
from ..unison_induction.forecast import natural
from ..unison_induction.score import deposits
from .law import Crossing


def summarize(x):
    return [float(np.mean(x)), float(np.std(x, ddof=1) / np.sqrt(len(x)))]


def cost(y, p):
    return float(np.sum(np.log(np.where(y, p, 1 - p))))


def estimate(readings):
    by = {k: np.asarray(v).T for k, v in readings.items()}
    fhat = {f: float(data[2].mean()) for (role, f), data in by.items() if role == "cal"}
    z, c, _, y, *_ = by["minus", 0]
    w = np.arange(16384) * np.pi / 8192

    def grid(t):
        p = (1 + np.cos(-2 * z - (c + fhat[0]) / 3 - t[:, None])) / 2
        return np.log(np.where(y, p, 1 - p)).sum(axis=1)

    fit = float(w[np.argmax(np.concatenate([grid(t) for t in np.array_split(w, 128)]))])
    result = dict(coil=fhat, phase=fit, expected=float(natural(-1)), tests={})
    for (arm, f), (z, c, _, y, q0, q6, m) in by.items():
        if arm in ("cal", "repeat"):
            continue
        q = Crossing.charges[arm]
        w = 0 if arm == "idle" else natural(q)

        def pred(q=q, w=w, sign=f, live=arm != "frozen"):
            return (1 + np.cos(2 * q * z - w + (q * (c + sign) / 3 if live else 0))) / 2

        p = pred()
        k = c + f
        electric = 0.5 * (m * m - 3 - k * k)
        share = p * (q * q / 2 - q * k)
        ll = cost(y, p)
        rivals = dict(
            fair=0.5,
            static=pred(live=False),
            no_turn=pred(w=0),
            opposite=pred(sign=-f),
            no_preload=pred(sign=0),
            full=pred(w=natural(q), live=True),
        )
        score = {
            key: (
                ll - cost(y, v)
                if np.all(np.where(y, v, 1 - v) > 0.0)
                else "excluded by zero probability"
            )
            for key, v in rivals.items()
        }
        if arm == "minus" and f != 0:
            fixed = cost(y, pred(w=fit, sign=fhat[f]))
            score.update(
                cal_fair=fixed - cost(y, 0.5),
                cal_frozen=fixed - cost(y, pred(w=fit, live=False)),
                cal_opposite=fixed - cost(y, pred(w=fit, sign=fhat[-f])),
            )
        result["tests"][f"{arm}:{f}"] = dict(
            n=len(y),
            observed=int(y.sum()),
            expected=float(p.sum()),
            z=float((y - p).sum() / np.sqrt(np.dot(p, 1 - p))),
            score=score,
            launch=summarize(q0),
            arrival=summarize(q6),
            charge=float(q * p.mean()),
            launch_residual=summarize(q0 - q * p),
            arrival_residual=summarize(q6 - q * p),
            electric=summarize(electric),
            share=float(share.mean()),
            residual=summarize(electric - share),
        )
    hold = [result["tests"][f"minus:{f}"] for f in fhat if f != 0]
    result["held"] = {k: float(sum(r["score"][k] for r in hold)) for k in hold[0]["score"]}
    for group in ("minus", "repeat"):
        z, c, _, y, *_ = by[group, 0]
        p = (1 + np.cos(-2 * z - c / 3 - natural(-1))) / 2
        test = (1 + np.cos(-2 * z - (c + fhat[0]) / 3 - fit)) / 2
        result[group] = deposits(y, p)
        result[group]["fit_vs_fixed"] = cost(y, test) - cost(y, p)
    return result
