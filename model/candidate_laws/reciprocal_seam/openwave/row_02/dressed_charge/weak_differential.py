"""Interfere an early and a late whole-chamber exchange at the pair threshold."""

from functools import cache
from itertools import product
import json

import numpy as np
from scipy.sparse.linalg import expm_multiply

from . import weak_threshold as q

p, meter = q.p, q.meter
SEED = 79044661258035
N = q.TRIALS
LEVELS = ("line", "vector", "zero")
LOAD = np.array([0, 1, 1, 1, 1, 1, 2])
CHARGE = np.array(meter.CHARGE_THIRDS)


def check(ok, text):
    if not ok:
        raise ValueError(text)


@cache
def opening(charged, bias=0):
    """Check all assignments. The whole swap exchanges loads and telescopes flux."""
    v, u, l, d = meter.LABELS
    f, weight = bias, 1.
    for a, b, x, y in ((d, v, l, u), (v, d, u, l),
                       (v, d, l, u) if charged else (v, d, u, l)):
        orders = [t for t in meter.repair_terms(a, b, f) if (t.left, t.right) == (x, y)]
        check({t.collar[0] for t in orders} == {0, 1}, "Collar copies")
        weight *= sum(float(t.amplitude)**2 for t in orders)
        f, = {t.flux for t in orders}
    check(weight == 1/8, "Order selection")
    # Verify the local write for an arbitrary incoming flux by its unit slope
    # and label-dependent increment (electric.flux_after).
    for x, y in product(meter.LABELS, repeat=2):
        t = meter.swap_term(x, y, f)
        check((t.left, t.right, t.amplitude, t.flux-f) == (y, x, 1, int(CHARGE[y]-CHARGE[x])),
              "Swap write")
    words = meter.k.angular.inventory()
    alphabet = np.array([v, u, l, d] if charged else [v, l, u, d])
    sites = (alphabet[words], alphabet[3-words])
    for bank, load, flux in zip(sites, (13, 11), (f-bias, bias-f), strict=True):
        check(np.all(LOAD[bank].sum(axis=1) == load) and
              np.all(CHARGE[bank].sum(axis=1) == -18+flux), "Unbalanced inventory")
    # Replacing every slot gives H's initial outward excess at A.
    return f, bias+(bias-f)


@cache
def evolve(level, exposure):
    return expm_multiply(-1j*exposure*q.generator(), q.arm(level)[1])


def visibility(s, t, wait, gains, charged=True, bias=0, local=0., common=0., copied=False,
               shift=0.):
    """Overlap <late|early>. Both final arrangements are (11,t) at A, (13,s) at H."""
    x, y = gains
    before, after = opening(charged, bias)
    if copied and before != after:
        return 0j

    def phase(a, h, field):
        # The local load term is a changed law. The common term acts on the total.
        return np.exp(-1j*wait*(float(field**2/36)+local*(x*a+y*h)+common*(a+h)))

    # Optional calibration pulse on A's angular line alone, with no copied flag.
    late = phase(13, 11, before)*np.exp(-1j*wait*shift*(s == "line"))
    early = phase(11, 13, after)*np.exp(-1j*wait*shift*(t == "line"))
    return (np.conj(late)*early
            * np.vdot(evolve(s, wait*x), evolve(s, wait*y))
            * np.vdot(evolve(t, wait*y), evolve(t, wait*x)))


def bank(rng, clocks, s, t, gains, **settings):
    counts = [p.sample(rng, q.yield_pair(s, t), visibility(s, t, wait, gains, **settings), N)
              for wait in p.WAITS]
    return dict(counts=counts, slope=p.price(counts, clocks, N))


def hand(rng, gain):
    """One neutral stock and one vacancy, odd against even in the actual appointment."""
    odd = np.array([1., -1.])/np.sqrt(2)
    generator = (np.eye(2)-np.eye(2)[::-1])/2
    return [p.sample(rng, 1., np.vdot(expm_multiply(-1j*gain*t*generator, odd), odd), N)
            for t in p.WAITS]


def times(a, b):
    values = [x*y for x in a for y in b]
    return min(values), max(values)


def divide(a, b):
    check(not b[0] <= 0 <= b[1], "Unresolved clock difference")
    return times(a, (1/b[1], 1/b[0]))


def agree(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def level_prices(rng, clocks):
    """New copies of the independent preparation clock, before the swap assay."""
    data = {s: q.record(rng, s, "zero", clocks) for s in LEVELS}
    data["pair"] = q.record(rng, "line", "line", clocks)
    base = data["zero"]["cost"]
    return data, {s: p.difference(v["cost"], base) for s, v in data.items() if s != "zero"}


def addition(pair, slope, difference):
    """Conditional split after independent removal of all other order phases."""
    gap = divide(slope, difference)
    return [(x+y)/2 for x, y in zip(pair, gap, strict=True)]


def compare(rng, clocks, prices, gains):
    hands = [hand(rng, g) for g in gains]
    delta = p.difference(*(p.price(c, clocks, N) for c in hands))
    k, r = prices["line"], prices["vector"]
    gap = p.difference(k, r)
    # This prediction uses no swapped copy.
    prediction = times(delta, gap)
    data = {a+"_"+b: bank(rng, clocks, a, b, gains) for a, b in product(LEVELS, repeat=2)}
    phi = {s: row["slope"] for s, row in data.items()}
    check(agree(prediction, phi["line_vector"]), "Withheld mixed line")
    inferred = {}
    for key, step in (("line_vector", gap), ("line_zero", k), ("vector_zero", r)):
        a, b = key.split("_")
        contrast = p.difference(phi[key], phi[a+"_"+a])
        inferred[key] = divide(contrast, step)
        check(agree(delta, inferred[key]), "Material timing")
        reverse = p.difference(phi[b+"_"+a], phi[b+"_"+b])
        check(agree(delta, divide(reverse, (-step[1], -step[0]))), "Reverse timing")
    split = None
    if not delta[0] <= 0 <= delta[1]:
        split = addition(prices["pair"], phi["line_line"], delta)
    return dict(hands=hands, difference=delta, prediction=prediction, records=data,
                inferred=inferred, conditional_addition=split)


def run():
    q.support()
    bias = q.bias()
    rng = np.random.default_rng(SEED)
    clocks = hand(rng, 1.)
    calibration, prices = level_prices(rng, clocks)
    same = compare(rng, clocks, prices, (1., 1.))
    gains = (1., .5)
    split = compare(rng, clocks, prices, gains)
    controls = {}
    for label, kwargs in (("plus", dict(bias=bias)), ("minus", dict(bias=-bias)),
                          ("neutral", dict(charged=False, bias=bias)),
                          ("common", dict(common=.25)), ("local", dict(local=.25)),
                          ("neutral_local", dict(charged=False, local=.25))):
        row = bank(rng, clocks, "line", "line", gains, **kwargs)
        row["uncorrected"] = addition(prices["pair"], row["slope"], split["difference"])
        controls[label] = row
    marked = [p.sample(rng, q.yield_pair("line", "line"),
                       visibility("line", "line", t, gains, copied=True), N) for t in p.WAITS]
    drift = {}
    for s, t in (("line", "vector"), ("line", "zero"), ("vector", "zero")):
        row = bank(rng, clocks, s, t, (1., 1.), shift=.1)
        gap = prices[s] if t == "zero" else p.difference(prices[s], prices[t])
        row["apparent"] = divide(row["slope"], gap)
        drift[s+"_"+t] = row
    check(not agree(drift["line_vector"]["apparent"], drift["line_zero"]["apparent"]),
          "Line-specific pulse mistaken for a clock change")
    for label, flux in (("plus", bias), ("minus", -bias)):
        row = controls[label]
        parked = bank(rng, clocks, "line", "line", (0., 0.), bias=flux)
        net = p.difference(row["slope"], parked["slope"])
        row.update(parked=parked, corrected=addition(prices["pair"], net, split["difference"]))
        check(agree(row["corrected"], split["conditional_addition"]), "Parked link correction")
    return dict(seed=SEED, trials=N, clocks=clocks, calibration=calibration, prices=prices,
                same=same, split=split, controls=controls, marked=marked, drift=drift)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
