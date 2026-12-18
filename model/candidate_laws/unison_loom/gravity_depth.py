"""First-law control on the delivered Loom surface measurements."""
import json

import numpy as np
from scipy.special import ndtr

from ..chime import sphere
from ..unison_dwell.read import receive
from .law import BOOKINGS, HERE
from .reader import replay, S
from .score import WINDOW
from .surface import read
from .surface_forecast import drive, oscillator


def pair(info, tape, frame):
    """Current on and off, first holding the external magnetization, then updating it."""
    d = {k: frame[k] for k in ("x0", "k", "j", "sgn", "V", "alpha", "P")}
    diff = tape["lo"]-tape["hi"]
    m = drive(info, diff, d)
    t = len(m)
    full = oscillator(d, m)
    held = oscillator(dict(d, j=np.zeros_like(d["j"])), m)
    words = sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    mask = np.any(words//27 != words//3 % 3, axis=2).T
    off = replay(info, dict(lo=diff/2, hi=-diff/2), mask, stop=WINDOW, source=0.)
    y = off["electric"] @ d["P"]
    o = np.vstack([np.zeros_like(y[0]), y[:-1]])
    z = (2*off["loop"][:,:,1]-3*off["loop"][:,:,3])/5
    g = (z*d["sgn"]) @ d["V"]
    # Neither forecast applies the first transfer until after the initial
    # loop. Use the same pre-transfer value on both sides of this exact
    # tie. Recombining kX + (g - kX) can otherwise flip a bit's orientation.
    if not np.allclose(g[0], full[1], rtol=0., atol=1e-13):
        raise ArithmeticError("initial loop changed before first transfer")
    g[0] = full[1]
    updated = np.stack([o, g, y], axis=1).reshape(-1, 8)
    scale = np.sqrt(S)*np.tile([np.ones(8), d["alpha"]**(-.5), np.ones(8)], (t, 1))
    return full, {"held":held, "updated":updated}, scale


def read_trial(name):
    info, tape, _, receipts = receive(HERE/"records"/name)
    d = read(name)   # checks both receipts against the manifest
    full, rivals, scale = pair(info, tape, d)
    t = len(full)//3
    reports = np.stack([d[col][:t] for col in ("o", "g", "y")], axis=1).reshape(-1, 8)
    rows = {}
    for key, off in rivals.items():
        delta = scale*(full-off)
        oriented = np.where(delta < 0, -1., 1.)*scale*(reports-off)
        rows[key] = abs(delta).ravel(), oriented.ravel()
    return rows, receipts[0]["active_sha256"], len(d["y"])


def threshold(d, z, c):
    """Use thresholds in detector deviations from the actual law's forecast."""
    p = ndtr(-c)
    slope = d.sum()*np.exp(-.5*c*c)/np.sqrt(2*np.pi) * np.log((1-p)/p)
    return dict(observed=int((z-d > c).sum()), expected_off=float(ndtr(-d-c).sum()),
                expected=float(len(z)*p), sd=float(np.sqrt(len(z)*p*(1-p))),
                entropy_slope_at_full=float(slope))


def compare(d, z):
    separation = float(d @ d)
    score = float(d @ z)
    return dict(n=len(z), kl=separation/2, gain=score-separation/2,
                fitted=score/separation, se=1/np.sqrt(separation),
                deviation=(score-separation)/np.sqrt(separation),
                thresholds={str(c):threshold(d,z,c) for c in (-1,0,1)})


def run():
    data = {f"L{l}-{s}":read_trial(f"L{l}-{s}") for l,s in BOOKINGS}
    omit = max(data, key=lambda key: data[key][2])
    def panel(keys):
        return {model:compare(*(np.concatenate([data[k][0][model][i] for k in keys])
                                for i in (0,1))) for model in ("held", "updated")}
    result = dict(omit=omit, runs={k:dict(active_sha256=r[1], **panel([k])) for k,r in data.items()})
    for name, level in [("L1",1), ("L2",2), ("shorter",2)]:
        keys = [k for k in data if k.startswith(f"L{level}-") and (name!="shorter" or k!=omit)]
        result[name] = panel(keys)
    return result


if __name__ == "__main__":
    result = run()
    (HERE/"gravity_depth.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for name in ("L1","L2","shorter"):
        print(name, result[name])
