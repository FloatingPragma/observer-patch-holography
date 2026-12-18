"""Signed and phase-independent checks on delivered hexagons. See LAPSE.md."""
import json

import numpy as np

from ..chime import sphere
from ..unison_dwell.read import receive
from .balance import design, loops
from .law import BOOKINGS, HERE
from .reader import H, S, replay
from .score import WINDOW


def incidence(info):
    """Keep the detector traversal at each corner, without a global reorientation."""
    all_faces = loops(info, design(info)[0])
    corners = np.flatnonzero(abs(all_faces).sum(axis=0) == 6)
    return corners, all_faces[:, corners]


def phase(c, z0, increments):
    """Opening half-phase at each write, starting with the first contrasts."""
    initial = np.asarray(z0)[None, :]
    changes = H*np.cumsum(increments, axis=0)
    return np.vstack([initial, initial+changes]) @ c / 2


def forecast(info, c, difference):
    """Only received contrasts and transactions enter the reference."""
    n, t = len(info["faces"]), info["passes"]
    words = sphere._codes(info).reshape(n, t, 3)
    triggers = (words//27 != words//3 % 3).any(axis=2).T
    pred = replay(info, dict(lo=difference/2, hi=-difference/2), triggers, stop=len(difference))
    theta = phase(c, np.sqrt(S)*difference[0]/2, pred["electric"][:-1])
    return theta, pred["loop"]


def read(info, tape):
    corners, c = incidence(info)
    lo, hi = tape["lo"][:WINDOW], tape["hi"][:WINDOW]
    theta, predicted = forecast(info, c, lo-hi)
    b0 = predicted[:, corners, 2]+1j*predicted[:, corners, 3]
    w = np.exp(1j*theta)*b0/2
    if np.max(abs(w.imag)) > 1.e-9 or np.max(abs(w.real)) > 1+1.e-9:
        raise ValueError("central phase and doublet trace disagree")
    # Independent readout. The next opening mean measures the preceding closing.
    opening = (lo+hi)/2
    increments = (tape["close"][:len(lo)-1]+opening[1:])/2
    measured = phase(c, np.sqrt(S)*(lo[0]-hi[0])/2, increments)
    b = tape["rate"][:len(lo), corners, 2]+1j*tape["rate"][:len(lo), corners, 3]
    v = np.arange(len(lo))[:, None]/4.
    y = np.exp(v/2)*(np.exp(1j*measured)*b).real/2
    square = (abs(b)**2-6)/4
    return dict(c=c, corners=corners, theta=theta, measured=measured,
                w=w.real, b=b, y=y, square=square)


def variance(g, mu, c):
    """Variance of sum(g*Y) including earlier increments and shared seams."""
    t = np.arange(len(g))
    # cosh is even. Two distinct hexagons share at most one edge.
    overlap = abs(c.T @ c) - 6*np.eye(c.shape[1])
    if np.any(overlap.diagonal()) or not np.isin(overlap, (0, 1)).all():
        raise ValueError("unexpected hexagon overlap")
    tail = (g*mu)[::-1].cumsum(axis=0)[::-1]
    def steps(k):
        return np.diff(np.cosh(t/k), prepend=1.)
    phase_var = (np.sum(tail**2, axis=1) @ steps(4)
                 + np.einsum("tf,fg,tg->t", tail, overlap, tail) @ steps(24))
    imprecision = .75*np.sum(g**2*np.exp(t[:, None]/4))
    return float(imprecision+phase_var)


def contrast(data, rival, *, square=False, start=0):
    """Additive weighted contrast and its variances at either endpoint."""
    mu = data["w"]**2 if square else data["w"]
    y = data["square"] if square else data["y"]
    weight = np.ones(len(mu)) if square else np.exp(-np.arange(len(mu))/4.)
    weight[:start] = 0.
    g = weight[:, None]*(mu-rival)
    def var(m):
        if square:
            return np.sum(g*g*(2.25+3*m))
        return variance(g, m, data["c"])
    return np.array([np.sum(g*(y-rival)), np.sum(g*(mu-rival)), var(mu), var(rival)])


def totals(data, start=0):
    w = data["w"]
    sheet = np.where(w < 0, -1., 1.)
    result = {
        "signed_vs_zero": contrast(data, 0., start=start),
        "signed_vs_sheet": contrast(data, sheet, start=start),
        "signed_vs_sheet_squared": contrast(data, sheet*w*w, start=start),
        "signed_vs_absolute": contrast(data, abs(w), start=start),
        "square_vs_one": contrast(data, 1., square=True, start=start),
        "square_vs_fourth": contrast(data, w**4, square=True, start=start),
    }
    return result


def summarize(stats):
    out = {}
    for k in stats[0]:
        observed, separation, refvar, altvar = np.sum([s[k] for s in stats], axis=0)
        if separation == 0:
            out[k] = None  # identical forecasts on this panel
            continue
        out[k] = dict(coefficient=observed/separation,
                      se_reference=np.sqrt(refvar)/separation,
                      se_rival=np.sqrt(altvar)/separation,
                      deviation_reference=(observed-separation)/np.sqrt(refvar),
                      deviation_rival=observed/np.sqrt(altvar))
    return out


def panel(records):
    values = np.concatenate([row["w"].ravel() for row in records])
    return dict(n=len(values), negative=int((values < 0).sum()),
                all=summarize([totals(r) for r in records]),
                later_n=sum(r["w"][1:].size for r in records),
                after_first=summarize([totals(r, 1) for r in records]))


def audit(info, data):
    corner = min(v for v in info["faces"][0] if v in data["corners"])
    j, = np.flatnonzero(data["corners"] == corner)
    c = data["c"][:, j]
    small = {k: value[:, j:j+1] for k, value in data.items() if k != "corners"}
    return dict(home=0, corner=corner, edges=np.flatnonzero(c).tolist(),
                orientations=c[c != 0].astype(int).tolist(),
                writes=[dict(write=t+1, theta=data["theta"][t, j],
                             measured_theta=data["measured"][t, j],
                             report=[b.real, b.imag], w=data["w"][t, j],
                             y=data["y"][t, j], square=data["square"][t, j])
                        for t, b in enumerate(data["b"][:, j])],
                scores=panel([small]))


def run():
    manifest = json.loads((HERE/"manifest.json").read_text())
    data, receipts = {}, {}
    example = "L2-7093"
    for l, seed in BOOKINGS:
        key = f"L{l}-{seed}"
        info, tape, _, proof = receive(HERE/"records"/key)
        if proof != manifest[key]["receipts"]:
            raise ValueError("different receipts")
        data[key] = read(info, tape)
        receipts[key] = dict(sha=proof[0]["active_sha256"], writes=info["passes"],
                             used=len(data[key]["w"]), n=data[key]["w"].size)
        if key == example:
            single = audit(info, data[key])
    out = dict(window=WINDOW, receipts=receipts, audit=dict(key=example, **single))
    l2 = [k for k in data if k.startswith("L2-")]
    omit = max(l2, key=lambda k: receipts[k]["writes"])
    out["omit"] = omit
    for name, keys in [("L1", [k for k in data if k.startswith("L1-")]),
                       ("L2", l2), ("shorter", [k for k in l2 if k != omit])]:
        out[name] = panel([data[k] for k in keys])
    return out


if __name__ == "__main__":
    result = run()
    (HERE/"lapse.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    for key in ["L1", "L2", "shorter"]:
        print(key, result[key]["n"])
        for name, stats in result[key]["all"].items():
            print(name, np.round(list(stats.values()), 4))
