"""Retain only eight modes and their measured currents after the opening."""
import json

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2, ncx2

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from . import reader, surface
from .law import BOOKINGS, HERE
from .surface import H, S

ENDS = (2, 3, 4, 8, 12, 24)
MODELS = ("wave", "weak", "no_force", "current_only", "frozen", "no_current",
          "zero", "one_frequency", "half_speed", "double_speed", "end_kick", "euler")


def opening(mesh, basis, difference):
    """Project the two-block and three-block products once, before any update."""
    z = np.sqrt(S)*difference/2
    if z.shape != (len(mesh.pair),):
        raise ValueError("only one opening allowed")
    turns = reader.pulses(ports.H[mesh.port], z)
    circulation = np.empty(mesh.corners)
    for faces, edges, backward in mesh.rings:
        gates = turns[edges]
        gates[backward] = reader.adjoint(gates[backward])
        product = gates[:, 0]
        for i in range(1, gates.shape[1]):
            product = gates[:, i] @ product
        diag = product.diagonal(axis1=-2, axis2=-1).imag
        circulation[faces] = (2*diag[:, :3].sum(axis=1)-3*diag[:, 3:].sum(axis=1))/5
    return z @ basis["P"], (circulation*basis["sgn"]) @ basis["V"]


def settings(info, difference):
    mesh = reader.layout(info)
    basis = surface.frame(info)
    x, g = opening(mesh, basis, difference)
    word = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    lower = word[mesh.pair[:, 0], :max(ENDS), mesh.slot[:, 0]].T
    currents = (lower//3 % 3-lower//27) @ basis["P"]
    return basis, dict(k=basis["round"], x0=x, g0=g, current=currents)


def predict(model, k, x0, g0, current):
    """Report pre-kick electric, magnetic and next electric for every write."""
    if model not in MODELS:
        raise ValueError("unknown forecast")
    if model == "zero":
        return np.zeros((len(current), 3, len(k)))
    frequency = np.full_like(k, k[0]) if model == "one_frequency" else k
    speed = {"half_speed": .5, "double_speed": 2., "no_force": 0.,
             "current_only": 0.}.get(model, 1.)
    angle = H*frequency*speed
    c, s = np.cos(angle), np.sin(angle)
    p = np.zeros_like(k)
    g = k*x0 if model == "weak" else g0
    if model == "current_only":
        g = np.zeros_like(k)
    out = []
    for j in current:
        if model == "no_current":
            j = np.zeros_like(j)
        if model in ("euler", "frozen"):
            end = p+j-angle*g
            next_g = g+angle*end if model == "euler" else g
        elif model == "end_kick":
            end, next_g = c*p-s*g+j, s*p+c*g
        else:
            end, next_g = c*(p+j)-s*g, s*(p+j)+c*g
        out.append((p, g, end))
        p, g = end, next_g
    return np.asarray(out)


def trial(key):
    info, tape, _, receipts = receive(HERE/"records"/key)
    if receipts != json.loads((HERE/"manifest.json").read_bytes())[key]["receipts"]:
        raise ValueError("delivery mismatch")
    basis, inputs = settings(info, tape["lo"][0]-tape["hi"][0])
    predictions = {name: predict(name, **inputs) for name in MODELS}
    n = len(inputs["current"])
    pre = (tape["lo"][:n]+tape["hi"][:n])/2
    g = (2*tape["rate"][:n, :, 1]-3*tape["rate"][:n, :, 3])/5
    actual = np.stack([pre @ basis["P"], (g*basis["sgn"]) @ basis["V"],
                       tape["close"][:n] @ basis["P"]], axis=1)
    precision = np.full((3, 8), S)
    precision[1] /= basis["alpha"]
    return {name: (actual-y)*np.sqrt(precision) for name, y in predictions.items()}


def fit(errors):
    loss = float(np.sum(errors**2))
    n = errors.size
    return dict(n=n, chi2=loss, tail=float(chi2.sf(loss, n)))


def upper_rms(n, loss):
    """One-sided 95% bound on the RMS mean error in detector standard deviations."""
    if chi2.cdf(loss, n) < .05:
        return None
    hi = max(n, loss)
    while ncx2.cdf(loss, n, hi) > .05:
        hi *= 2
    root = brentq(lambda v: ncx2.cdf(loss, n, v)-.05, 0, hi)
    return float(np.sqrt(root/n))


def score(rows, end):
    # Write 1 determines the opening. Exclude its three responses from all scores.
    panel = {k: np.concatenate([row[k][1:end] for row in rows]) for k in MODELS}
    ref = panel["wave"]
    result = fit(ref)
    result["upper_rms95"] = upper_rms(result["n"], result["chi2"])
    result["electrical_open"] = fit(ref[:, 0])
    result["magnetic"] = fit(ref[:, 1])
    result["electrical_close"] = fit(ref[:, 2])
    result["dipole"] = fit(ref[:, :, :3])
    result["quadrupole"] = fit(ref[:, :, 3:])
    controls = {}
    for name, errors in panel.items():
        if name == "wave":
            continue
        stats = fit(errors)
        gap = errors-ref
        sd = float(np.linalg.norm(gap))
        gain = (stats["chi2"]-result["chi2"])/2
        controls[name] = dict(**stats, wave_gain=gain, expected_if_wave=sd**2/2,
                              sd=sd, z_if_wave=(gain-sd**2/2)/sd)
    result["controls"] = controls
    return result


def run():
    manifest = json.loads((HERE/"manifest.json").read_bytes())
    rows = {k: trial(k) for k in (f"L{l}-{s}" for l, s in BOOKINGS)}
    omit = max(rows, key=lambda k: manifest[k]["writes"])
    out = dict(omit=omit, individual={})
    for key, row in rows.items():
        out["individual"][key] = dict(active_sha256=manifest[key]["receipts"][0]["active_sha256"],
                                      through4=fit(row["wave"][1:4]), through8=fit(row["wave"][1:8]))
    for label, level in (("L1", 1), ("L2", 2), ("shorter", 2)):
        group = [v for k, v in rows.items() if k.startswith(f"L{level}-")
                 and (label != "shorter" or k != omit)]
        out[label] = {str(t): score(group, t) for t in ENDS}
    return out


if __name__ == "__main__":
    (HERE/"short_wave.json").write_text(json.dumps(run(), indent=2, allow_nan=False)+"\n")
