"""One tick at most per observed trace. See TICK.md for the clock convention."""
import json

import numpy as np

from ..unison_dwell.read import receive
from . import lapse
from .law import BOOKINGS, HERE
from .score import WINDOW


def measure(quadratures):
    """A home needs only the two components of its own corner's doublet report."""
    raw = np.asarray(quadratures, float)
    if raw.shape[-1:] != (2,) or not np.isfinite(raw).all():
        raise ValueError("expected finite pairs")
    return (np.sum(raw**2, axis=-1)-6)/4


def counter(partial_sums):
    """Cumulative ticks starting from zero. Never retract or issue two at once."""
    sums = np.asarray(partial_sums, float)
    if sums.ndim != 1 or not np.isfinite(sums).all():
        raise ValueError("expected a sequence of finite partial sums")
    ticks = np.empty(len(sums), dtype=int)
    count = 0
    for k, total in enumerate(sums, 1):
        count += int(k*total >= (count+1)**2)
        ticks[k-1] = count
    return ticks


def bound(m, alpha=.05):
    """Conditional count bounds simultaneous across prefixes of this panel."""
    mean = np.asarray(m, float)
    if (mean.ndim != 1 or not len(mean) or not np.isfinite(mean).all()
            or np.min(mean) < 0 or np.max(mean) > 1+1e-9 or not 0 < alpha < 1):
        raise ValueError("expected squared heights and a valid tail probability")
    cumulative = np.cumsum(mean)
    variance = 2.25*len(mean)+3*cumulative[-1]
    x = np.log(2/alpha)
    h = np.sqrt(2*variance*x)+1.5*x
    return dict(total_mean=float(cumulative[-1]), variance=float(variance), h=float(h),
                low=int(counter(cumulative-h)[-1]), high=int(counter(cumulative+h)[-1]),
                on_means=int(counter(cumulative)[-1]))


def compare(q, m):
    """Keep archived order, including every negative intensity estimate."""
    if q.shape != m.shape or q.ndim != 1:
        raise ValueError("one forecast for each report")
    sums = np.cumsum(q)
    return dict(n=len(q), count=int(counter(sums)[-1]), total=float(sums[-1]),
                reference=bound(m), unit=bound(np.ones_like(m)),
                squared=bound(m*m), zero=bound(np.zeros_like(m)))


def trial(info, tape):
    corners, c = lapse.incidence(info)
    corner = min(v for v in info["faces"][0] if v in corners)
    slot, = np.flatnonzero(corners == corner)
    # Complete local run, before consulting any other channel.
    q = measure(tape["rate"][:, corner, 2:])
    counts = counter(np.cumsum(q))

    # The receiver scores forecasts in the original limited window only.
    observed = measure(tape["rate"][:WINDOW, corners, 2:])
    delta = tape["lo"][:WINDOW]-tape["hi"][:WINDOW]
    _, forecast = lapse.forecast(info, c, delta)
    means = np.sum(forecast[:, corners, 2:]**2, axis=-1)/4
    local = dict(home=0, corner=int(corner), writes=len(q), ticks=int(counts[-1]),
                 tick_writes=(np.flatnonzero(np.diff(counts, prepend=0))+1).tolist(),
                 window=compare(q[:WINDOW], means[:, slot]))
    return local, observed.ravel(), means.ravel()


def run():
    manifest = json.loads((HERE/"manifest.json").read_text())
    local, readings = {}, {}
    for level, seed in BOOKINGS:
        key = f"L{level}-{seed}"
        info, tape, _, receipts = receive(HERE/"records"/key)
        if receipts != manifest[key]["receipts"]:
            raise ValueError("unmatched archive")
        row, q, m = trial(info, tape)
        local[key] = dict(row, active_sha256=receipts[0]["active_sha256"])
        readings[key] = q, m
    l1 = [k for k in readings if k.startswith("L1-")]
    l2 = [k for k in readings if k.startswith("L2-")]
    longest = max(l2, key=lambda key: local[key]["writes"])
    def pooled(keys):
        q, m = (np.concatenate(col) for col in zip(*(readings[k] for k in keys), strict=True))
        return dict(keys=keys, **compare(q, m))
    return dict(window=WINDOW, coverage=.95, omit=longest, local=local,
                L1=pooled(l1), L2=pooled(l2), shorter=pooled([k for k in l2 if k != longest]))


if __name__ == "__main__":
    result = run()
    (HERE/"tick.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    for key in ("L1", "L2", "shorter"):
        row = result[key]
        print(key, row["count"], row["n"],
              {k:(row[k]["low"],row[k]["high"]) for k in ("reference","unit","squared","zero")})
