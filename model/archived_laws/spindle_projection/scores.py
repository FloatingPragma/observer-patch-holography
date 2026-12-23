"""Conditional sign comparisons. No fitting to the scored outcomes."""

from math import log, sqrt
import numpy as np
from model.candidate_laws.unison_spindle.relative_orientation.transfer import score
from .travel import OMEGA
from . import channel


def tolerance(w):
    return sqrt(log(2000) * (w @ w) / 2)


def envelope(p, q, y, groups):
    """Residualize against all fixed density matrices, one per class.

    The effect is q q*. Let D_g be each group's sum of residual-weighted
    effects. The largest possible null expectation is the sum of the
    largest eigenvalues of D_g, even if a separate mixed state is chosen
    adversarially in every group.
    """
    w = np.zeros_like(p, dtype=float)
    leakage = 0.0
    rank = 0
    a, b = np.triu_indices(5, 1)
    for label in np.unique(groups):
        idx = groups == label
        v = q[idx]
        effect = v[:, :, None] * v[:, None, :].conj()
        cross = effect[:, a, b]
        design = np.column_stack([abs(v) ** 2, cross.real, cross.imag])
        coef, _, r, _ = np.linalg.lstsq(design, p[idx], rcond=1e-11)
        rank += int(r)
        w[idx] = p[idx] - design @ coef
        D = np.einsum("i,ijk->jk", w[idx], effect)
        leakage += np.linalg.eigvalsh(D)[-1]
    return dict(
        n=len(p),
        rank=rank,
        upper=float(leakage),
        observed=float(w @ y),
        projected=float(w @ p),
        allowance=tolerance(w) + 1e-7,
    )


def contrasts(data, sel):
    y = data["y"][sel]

    def loglike(name):
        p = data[name][sel]
        if not np.all((0 < p) & (p < 1)):
            raise ValueError("deterministic or invalid probability")
        return float(np.log(np.where(y, p, 1 - p)).sum())

    x = loglike("retained")
    return dict(
        n=len(y),
        positive=int(y.sum()),
        expected=float(data["retained"][sel].sum()),
        log_advantage={k: x - loglike(k) for k in ("reset", "dephased", "stopped")},
    )


def combined(rows):
    return {k: np.concatenate([row[k] for row in rows]) for k in rows[0]}


def summarize(rows, early, mode):
    d = combined(rows)
    neg = d["negative"]
    out = {}
    parity = d["home"][neg] % 2
    out["channel"] = channel.bound(
        d["word"][neg], d["q"][neg], d["retained"][neg], d["y"][neg], parity
    )
    out["internal"] = channel.internal(d["coeff"][neg], d["y"][neg], parity, mode)
    for name, sel in (
        ("primary", neg),
        ("twice", neg & d["twice"]),
        ("positive", ~neg),
    ):
        s = contrasts(d, sel)
        for group, settings in (("parity", d["home"] % 2), ("address", d["home"])):
            s[group] = envelope(
                d["retained"][sel], d["q"][sel], d["y"][sel], settings[sel]
            )
        s["step"] = score(d["coeff"][sel], d["y"][sel], OMEGA[mode], 1 / 3)
        out[name] = s
    chances, hits, signals = zip(*early, strict=True)
    chance = np.concatenate(chances)
    signs = combined(signals)
    count = int(np.concatenate(hits).sum())
    if count != len(signs["y"]):
        raise ValueError("missing later signs")
    out["ahead"] = dict(
        homes=len(chance),
        expected=float(chance.sum()),
        readings=count,
        allowance=tolerance(np.ones_like(chance)),
        all=contrasts(signs, np.ones(count, bool)),
        twice=contrasts(signs, signs["twice"]),
    )
    return out
