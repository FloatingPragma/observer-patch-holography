"""Conditional exterior response and predictable transfer comparisons on Loom.

The first comparison holds the gate open. Radius comes from the settings,
with no detector readings used to select the exterior. The second uses
only ticks completed before each active write to order the endpoints.
"""
import json

import numpy as np
from scipy.optimize import brentq
from scipy.special import betaln
from scipy.stats import ncx2

from ..chime import sphere
from ..unison_dwell.read import receive
from . import hand_clock, lapse, reader, ruler
from .law import BOOKINGS, HERE
from .score import WINDOW

RIM = 3/4
CONTROL = 1/8


def lever(r):
    return 2*(r**2/RIM**3-1/r)


def exterior(info, tape):
    corners, incidence = lapse.incidence(info)
    diff = tape["lo"][:WINDOW]-tape["hi"][:WINDOW]
    _, pred = lapse.forecast(info, incidence, diff)
    f = np.sum(pred[:, corners, 2:]**2, axis=-1)/4
    # Independent opening calculation, directly from the two path settings.
    paths = ruler.settings(info, tape["lo"][0], tape["hi"][0])
    opening = np.sum(paths["x"]*paths["n"], axis=1)**2
    if not (np.array_equal(corners, paths["faces"]) and
            np.allclose(f[0], opening, rtol=0, atol=1e-11)):
        raise ValueError("different opening radii")
    f[0] = opening
    raw = tape["rate"][:len(f), corners, 2:]
    radius = np.sqrt(np.maximum(0., 1-f))
    selected = radius > RIM
    def totals(mask):
        return np.array([mask.sum(), f[mask].sum(), lever(radius[mask]).sum(),
                         reader.S*np.sum(raw[mask]**2)])
    return dict(opening=totals(selected & (np.arange(len(f))[:, None] == 0)),
                window=totals(selected))


def sensitivity(stats):
    count, base, weight, y = stats
    if not (count > 0 and weight > 0):
        raise ValueError("no exterior offers")
    scale = 4*reader.S
    def total(m):
        return ncx2(2*count, scale*(base+m*weight))
    def lower_tail(m):
        return float(total(m).cdf(y))
    # Invert the exact lower-tail size-.05 test over nonnegative m. If
    # m=0 itself fails, the confidence set in this family is empty.
    upper = None
    if lower_tail(0) >= .05:
        hi = 1.
        while lower_tail(hi) > .05:
            hi *= 2
        upper = float(brentq(lambda m: lower_tail(m)-.05, 0., hi))
    return dict(n=int(count), observed_statistic=float(y),
                mean_base=float(base/count), mean_lever=float(weight/count),
                measured_mean=float((y-2*count)/(scale*count)),
                m_estimate=float(((y-2*count)/scale-base)/weight),
                m_se_at_zero=float(total(0).std()/(scale*weight)),
                upper95=upper, lower_tail_zero=lower_tail(0),
                lower_tail_control=lower_tail(CONTROL),
                power_zero_against_control=float(total(0).cdf(total(CONTROL).ppf(.05))))


def contacts(info, tape):
    mesh = reader.layout(info)
    ticks = hand_clock.increments(tape["rate"], hand_clock.addresses(info["faces"]))
    earlier = ticks.cumsum(axis=0)-ticks
    i, j = mesh.pair.T
    gap = earlier[:, j]-earlier[:, i]
    codes = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    word = codes[i, :, mesh.slot[:, 0]].T
    a, b, x = word//27, word//9 % 3, word//3 % 3
    solo = (a == 1) ^ (b == 1)
    landed = x != 1
    predicted = (a+b-2)*(tape["lo"]-tape["hi"]) > 0
    if not np.array_equal(landed[solo], predicted[solo]):
        raise ValueError("comparator does not predict destination")
    out = []
    for charge in (-1, 1):
        selected = solo & (a+b-2 == charge)
        unequal = selected & (gap != 0)
        out.append([selected.sum(), (selected & (a != x)).sum(),
                    unequal.sum(), (unequal & (landed == (gap > 0))).sum()])
    return np.array(out)


def direction(counts):
    total, moved, n, k = map(int, counts)
    def threshold(p):
        return (betaln(k+1, n-k+1)-k*np.log(p)-(n-k)*np.log1p(-p)-np.log(20))
    def gain(p):
        return float(k*np.log(.5/p)+(n-k)*np.log(.5/(1-p)))
    low = brentq(threshold, 1e-15, k/n) if k else 0.
    high = brentq(threshold, k/n, 1-1e-15) if k < n else 1.
    return dict(solitary=total, moved=moved, tie=total-n, compared=n, slower=k,
                rate=k/n if n else None, interval95=[low, high],
                fair_over_55=gain(.55), fair_over_45=gain(.45))


def run():
    manifest = json.loads((HERE/"manifest.json").read_bytes())
    book = {}
    for level, seed in BOOKINGS:
        key = f"L{level}-{seed}"
        info, tape, _, receipts = receive(HERE/"records"/key)
        if receipts != manifest[key]["receipts"]:
            raise ValueError("wrong delivery")
        book[key] = dict(active_sha256=receipts[0]["active_sha256"], writes=info["passes"],
                         contacts=contacts(info, tape), **exterior(info, tape))
    omit = max(book, key=lambda k: book[k]["writes"])
    out = dict(rim=RIM, control=CONTROL, omit=omit, individual={})
    for key, data in book.items():
        out["individual"][key] = {k: v.tolist() if isinstance(v, np.ndarray) else v
                                  for k, v in data.items()}
    for name, level in (("L1", 1), ("L2", 2), ("shorter", 2)):
        rows = [v for k, v in book.items() if k.startswith(f"L{level}-")
                and (name != "shorter" or k != omit)]
        counts = sum(v["contacts"] for v in rows)
        out[name] = dict(writes=sum(v["writes"] for v in rows),
                         opening=sensitivity(sum(v["opening"] for v in rows)),
                         window=sensitivity(sum(v["window"] for v in rows)),
                         vacancy=direction(counts[0]), double=direction(counts[1]),
                         both=direction(counts.sum(axis=0)))
    return out


if __name__ == "__main__":
    (HERE/"gravity_direct.json").write_text(json.dumps(run(), indent=2, allow_nan=False)+"\n")
