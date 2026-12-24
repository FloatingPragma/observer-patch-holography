"""Opening hand probabilities and electric variance tests on delivered Loom packets."""
import json

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from .balance import design, loops
from .law import HERE, BOOKINGS
from .reader import H, S, RESET, layout

NOISE = 1/S   # average of two independent opening errors with variance 2/S


def projectors(home):
    plus = RESET * np.array([1., 1., 1., 1j if home % 2 else 1., 1.])
    p = np.outer(plus, plus.conj())
    return np.stack([p, np.eye(5)-p])


def kraus(home):
    """K[outcome, index] = |reset><index| P_outcome."""
    return RESET[None, None, :, None]*projectors(home)[:, :, None, :]


def hand_prediction(info, contrast):
    """Propagate local densities, independently of the ray decoder, for write one."""
    grid = layout(info)
    codes = sphere._codes(info)[:, :3].astype(int)
    changed = codes//27 != codes//3 % 3
    clock = np.diag(np.exp(-1j*np.pi/6*np.array([0., 0., 0., 1., 1.])))
    rho = np.tile(clock @ np.outer(RESET, RESET.conj()) @ clock.conj().T, (grid.n, 1, 1))
    for stage in grid.visits:
        for k in stage:
            i, j = grid.pair[k]
            slot = grid.slot[k, 0]
            w = codes[i, slot]
            swap = changed[i, slot] and (w//27 + w//9 % 3) % 2 == 1
            u = ports.pulse(grid.port[k], contrast[k])
            v = u.conj().T
            a, b = u @ rho[i] @ v, v @ rho[j] @ u
            # At opening the registered link equals the local turn.
            if swap:
                a, b = v @ b @ u, u @ a @ v
            rho[i], rho[j] = a, b
    asked = np.flatnonzero(changed.any(axis=1))
    p = np.stack([projectors(i)[0] for i in asked])
    def born(density):
        return np.einsum("nij,nji->n", p, density[asked]).real
    coherent = born(rho)
    rho[:, 3:, :3] = rho[:, :3, 3:] = 0.
    return asked, coherent, born(rho)


def electric_modes(info):
    """Orthonormal circulating seam modes and their variance per unit kappa."""
    D, _ = design(info)
    c = loops(info, D)
    area = abs(c).sum(axis=0)/6
    u, d, _ = np.linalg.svd(c/np.sqrt(area), full_matrices=False)
    keep = d > 1.e-10
    u, d = u[:, keep], d[keep]
    if len(d) != c.shape[0]-D.shape[0]+1 or np.max(abs(D @ u)) > 1.e-10:
        raise ValueError("wrong circulating subspace")
    # The measured Im tr_3 E is sqrt(6) times the normalized central coordinate.
    return u, 3*d/np.sqrt(1-(H*d/2)**2)


def trial(name, archive):
    info, tape, signs, receipts = receive(HERE/"records"/name)
    if receipts != archive["receipts"]:
        raise ValueError("receipt mismatch")
    lo, hi = tape["lo"][0], tape["hi"][0]
    average, difference = (lo+hi)/2, (lo-hi)/2
    asked, p, q = hand_prediction(info, np.sqrt(S)*difference)
    if not np.array_equal(asked, np.flatnonzero(signs[0])):
        raise ValueError("different trigger mask")
    y = signs[0, asked] > 0
    u, gain = electric_modes(info)
    return dict(average=average, difference=difference, circulating=average @ u,
                gain=gain, observed=y, coherent=p, dephased=q)


def upper(values, gain=None):
    """Invert the lower tail of the sum of standardized squares."""
    n = values.size
    noise = values**2
    threshold = chi2.ppf(.05, n)
    if gain is None:
        gain = np.ones_like(values)
    def stat(v):
        return float(np.sum(noise/(NOISE+v*gain)))
    limit = 0.
    if stat(0.) > threshold:
        hi = max(1., float(noise.sum()/(threshold*gain.min())))
        limit = brentq(lambda v: stat(v)-threshold, 0., hi)
    return dict(rank=n, second_moment=float(noise.mean()), chi2_zero=stat(0.),
                upper_tail_zero=float(chi2.sf(stat(0.), n)), upper95=limit,
                chi2_unit=stat(1.), log_lower_tail_unit=float(chi2.logcdf(stat(1.), n)))


def summarize(rows):
    def join(key):
        return np.concatenate([v[key] for v in rows])
    y, p, q = map(join, ("observed", "coherent", "dephased"))
    def scores(pred):
        prob = np.where(y, pred, 1-pred)
        if np.any((prob <= 0) | (prob > 1)):
            raise ValueError("invalid likelihood")
        return dict(nll=float(-np.log(prob).sum()), brier=float(np.mean((pred-y)**2)),
                    expected_plus=float(pred.sum()))
    a, b = scores(p), scores(q)
    return dict(signs=dict(asked=y.size, plus=int(y.sum()), coherent=a, dephased=b,
                           gain_vs_dephased=b["nll"]-a["nll"]),
                difference_second_moment=float(np.mean(join("difference")**2)),
                independent=upper(join("average")), cycle=upper(join("circulating")),
                quiet=upper(join("circulating"), join("gain")))


def run():
    book = json.loads((HERE/"manifest.json").read_text())
    data = {f"L{l}-{s}": trial(f"L{l}-{s}", book[f"L{l}-{s}"]) for l, s in BOOKINGS}
    out = dict(runs={k:dict(active_sha256=book[k]["receipts"][0]["active_sha256"],
                           **summarize([v])) for k, v in data.items()})
    longest = max((k for k in data if k.startswith("L2-")), key=lambda k: book[k]["writes"])
    out["omit"] = longest
    for label, level in [("L1", 1), ("L2", 2), ("shorter", 2)]:
        out[label] = summarize([v for k,v in data.items() if k.startswith(f"L{level}-")
                                and (label != "shorter" or k != longest)])
    return out


if __name__ == "__main__":
    result = run()
    (HERE/"quantum_check.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    for key in ("L1", "L2", "shorter"):
        print(key, result[key])
