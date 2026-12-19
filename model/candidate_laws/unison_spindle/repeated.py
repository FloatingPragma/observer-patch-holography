"""Two repeated transmissions, with no synchronization between receivers."""
import json

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ..chime import sphere
from ..unison_loom import balance, reader
from . import charged_flight as cf, clock, return_redshift, round_trip as rt, spread

# Contact, first and last decision writes. Chosen on transactions and incidence.
PAIRS = {
    "L2-6093": ((474, 3, 31), (10, 7, 31)),
    "L2-7093": ((289, 15, 39), (454, 15, 37)),
    "L2-8093": ((83, 5, 19), (144, 5, 15)),
    "L2-9093": ((134, 2, 12), (94, 3, 13)),
}


def alternatives(info, mesh, contrast, pair):
    """The sixteen comparison settings, in order of flips from the record."""
    words = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    ledger = words[mesh.pair[:, 0], :, mesh.slot[:, 0]].T
    gains = ledger//3 % 3-ledger//27
    rows = np.tile(gains[:clock.STOP], (16, 1, 1))
    for i, (e, k) in enumerate((e, k) for e, a, b in pair for k in (a, b)):
        alt = 1-2*int(contrast[k-1, e] > 0)
        if (ledger[k-1, e]//27+ledger[k-1, e]//9 % 3) % 2 != 1:
            raise ValueError("the appointment has no choice")
        mask = (np.arange(16) & (1 << i)) != 0
        rows[mask, k-1, e] += alt
        rows[mask, k, e] -= alt
    return rows


def stations(info, pair):
    """Earliest dependencies and the minimum lead at both ends of a repeat."""
    B = balance.design(info)[0].astype(int)
    C = abs(balance.loops(info, B)).astype(int)
    steps = shortest_path((C.T@C) > 0, directed=False, unweighted=True).astype(int)
    lag = np.stack([steps[C[e] > 0].min(axis=0) for e, _, _ in pair])
    dates = np.array([s[1:] for s in pair])
    times = (dates[:, :, None]+lag[:, None, :]).reshape(4, -1)
    delta = times[2:]-times[:2]
    lead = np.maximum(0, delta.min(axis=0))+np.minimum(0, delta.max(axis=0))
    eligible = (lag.min(axis=0) >= 1) & (lag.max(axis=0) <= 7)
    return times, np.where(eligible, lead, 0)


def shifted(y, base, alt):
    """Least gain over shifts of one signed response, fitting a real multiplier."""
    common = (base+alt)/2
    pulse = base-common
    observed = y-common
    scores = []
    for lag in (-3, -2, -1, 1, 2, 3):
        last = len(y)+min(0, lag)
        wave = np.zeros_like(pulse[:last])
        wave[max(0, lag):] = pulse[max(0, -lag):last-lag]
        norm = np.sum(wave**2)
        if norm <= 0:
            raise ValueError("no response in the comparison window")
        gain = np.sum(wave*observed[:last])/norm
        error = observed[:last]-gain*wave
        scores.append(float((np.sum(error**2)-np.sum((y[:last]-base[:last])**2))/6))
    return min(scores)


def directional(y, base, alt, bits, pair, lead):
    """A signed difference between the two receiver groups on one set of reports."""
    left, right = lead >= 2, lead <= -2
    if not left.any() or not right.any():
        return None
    contrast = left/left.sum()-right/right.sum()
    groups = np.zeros((2, *y.shape))
    control = np.zeros_like(y)
    per_launch = []

    def noise(w):
        sd = np.sqrt(3)*np.linalg.norm(w)
        if not sd > 0:
            raise ValueError("unresolved receiver contrast")
        return sd

    for i, t in enumerate(k for _, a, b in pair for k in (a, b)):
        region = slice(t, t+spread.LAGS)
        main, side = spread.axes(base[region], alt[i][region], bits[i])
        weight = contrast if i < 2 else -contrast
        # The disclosed conditional means fix the time weights before scoring.
        profile = np.maximum(0., spread.dot(main, base[region])@weight)
        coeff = profile[:, None, None]*weight[None, :, None]
        groups[i % 2, region] += coeff*main
        control[region] += coeff*side
        sd = noise(main*coeff)
        per_launch.append(float(np.sum(y[region]*main*coeff)/sd))
    total = groups.sum(axis=0)
    sd = noise(total)
    return dict(observed=float(np.sum(y*total)/sd), expected=float(np.sum(base*total)/sd),
                transverse=float(np.sum(y*control)/noise(control)),
                individual=per_launch,
                dates=[float(np.sum(y*g)/noise(g)) for g in groups])


def field(mesh, tape, contrast, rows, pair, times, lead):
    """Test one changed decision at a time at the remote loop meters."""
    ids = np.flatnonzero(abs(lead) >= 2)

    def predict(k):
        return rt.predict(mesh, contrast[0]/np.sqrt(12), rows[k])[0][:, ids]

    base = predict(0)
    y = tape["rate"][:len(base), ids]
    paths = [predict(1 << i) for i in range(4)]
    results = []
    for i, alt in enumerate(paths):
        first = times[i, ids]
        before = np.arange(len(base))[:, None] < first
        if not np.array_equal(alt[before], base[before]):
            raise ValueError("premature dependence")
        change = base-alt
        front = change[first, np.arange(len(ids))]
        gap = np.linalg.norm(front, axis=1)/np.sqrt(3)
        if gap.min() < 1.e-10:
            raise ArithmeticError("unresolved numerical difference")
        gain = (y-(base+alt)/2)*change/3
        results.append(dict(min_sd=float(gap.min()), max_sd=float(gap.max()),
                            onset=float(gain[first, np.arange(len(ids))].sum()),
                            gain=float(gain.sum()), expected=float(np.sum(change**2)/6),
                            shifted=shifted(y, base, alt)))
    bits = [int(contrast[k-1, e] > 0) for e, a, b in pair for k in (a, b)]
    test = directional(y, base, paths, bits, pair, lead[ids])
    return dict(meters=ids.tolist(), decisions=results, directional=test)


def limits(pair, lead, width):
    """Width is the full uncertainty interval in writes, twice the error radius."""
    gaps = [b-a for _, a, b in pair]
    if not 0 < width < min(gaps):
        raise ValueError("need positive, ordered arrival gaps")
    if min(max(lead), -min(lead)) <= width:
        return None
    # Trapezoidal upper bounds on the two log gap ratios.
    cost = sum(2*g*width/(g*g-width**2) for g in gaps)
    return dict(rate=cost, ratio=(max(gaps)+width)/(max(gaps)-width))


def hands(info, contrast, signs, lead, pair, width):
    """A home uses its incident meter with the largest robust lead."""
    faces = np.array(info["faces"])
    chosen = faces[np.arange(len(faces)), abs(lead[faces]).argmax(axis=1)]
    cap = limits(pair, lead[chosen], width)
    if cap is None:
        return None
    margin = abs(lead[chosen])-width
    tracks, _ = cf.traces(info, signs)
    tracks = tracks[tracks["write"] <= clock.STOP]
    data = clock.design(info, contrast[:clock.STOP], signs[:clock.STOP])
    for a, b in (("end", "receiver"), ("write", "write"), ("age", "age"), ("plus", "plus")):
        if not np.array_equal(tracks[a], data[b]):
            raise ValueError("wrong clock origin")
    use = margin[tracks["origin"]] > 0
    data, tracks = data[use], tracks[use]
    origins = tracks["origin"]
    m = margin[origins]
    side = lead[chosen[origins]] > 0
    charged = (tracks["opening"] == tracks["closing"]) & (tracks["opening"] != 0)
    nominal = abs(clock.amplitude(data, clock.LOW, clock.LOW*clock.RHO))**2
    if not np.all((nominal > 0) & (nominal < 1)):
        raise ArithmeticError("singular nominal response")
    count = 512
    lo, hi = return_redshift.envelope(data, count)

    def scores(bound):
        # log(3)/(2*pi) < .175. Round the angle cap up to the end of its cell.
        top = .175*bound/m
        cell = np.floor(count*top/(3.14/6)).astype(int)
        if cell.max() >= count:
            raise ValueError("angle beyond the probability grid")
        i = np.arange(len(data))
        q = np.clip(nominal, lo[i, cell], hi[i, cell])
        if not np.all((q > 0) & (q < 1)):
            raise ArithmeticError("singular comparison")
        return np.log(np.where(data["plus"], nominal/q, (1-nominal)/(1-q)))

    comoving = scores(cap["rate"])
    static = scores(2*.663)
    panels = {}
    for name, mask in (("all", np.ones(len(data), bool)), ("charged", charged)):
        panels[name] = dict(signs=int(mask.sum()), comoving=float(comoving[mask].sum()),
                            static=[float(static[mask & (side == s)].sum()) for s in (True, False)])
    return dict(**cap, homes=np.flatnonzero(margin > 0).tolist(), **panels)


def panel(key):
    info, tape, signs = cf.delivery(key)
    pair = PAIRS[key]
    mesh = reader.layout(info)
    contrast = tape["lo"]-tape["hi"]
    rows = alternatives(info, mesh, contrast, pair)
    times, lead = stations(info, pair)
    return dict(sources=mesh.pair[np.array(pair)[:, 0]].tolist(), pair=pair,
                extremes=[int(max(lead)), int(-min(lead))],
                field=field(mesh, tape, contrast, rows, pair, times, lead),
                narrow=hands(info, contrast, signs, lead, pair, 1),
                wide=hands(info, contrast, signs, lead, pair, 3))


if __name__ == "__main__":
    print(json.dumps({key:panel(key) for key in PAIRS}, indent=2, allow_nan=False))
