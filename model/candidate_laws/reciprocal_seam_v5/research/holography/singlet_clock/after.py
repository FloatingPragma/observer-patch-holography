"""What the nine observers can check once all preparation instruments have left."""

import json

import numpy as np
from scipy.optimize import minimize_scalar

from . import charge as c
from . import meter as m
from . import records, replay, spectrum as s

STOPS = (0, 1000003)
LENGTH = 256
SCORE_N = 2**27
CURVE_N = 2**16
UNIT = 10**7
# Simultaneous bounds on the retained copies. Total questions: 2,060.
LOG = np.log(2*4096/.01)
HALF = np.sqrt(LOG/(2*CURVE_N)) + 1e-6
SCORE_ERR = np.sqrt(2*LOG/SCORE_N) + 1e-6


def scores(offset):
    receipt = json.loads((replay.HERE / "stability.json").read_bytes())
    return np.array(receipt["weights"][offset])/100000, receipt["cases"][offset]["target"]


def delayed(x, gate, weights):
    """Average the score over twelve delays using binary factors for each uniform."""
    w, v = gate.phases, gate.axes
    ratio = w[:, None]*w.conj()
    kernel = np.ones_like(ratio)
    for _ in range(18):
        kernel *= (1+ratio)/2
        ratio *= ratio
    effect = v.conj().T @ (v*np.repeat(weights, 5)[:, None])
    y = v.conj().T @ x
    # Zero-mode multiplier is exactly one. Do not accumulate phase modulus errors.
    np.fill_diagonal(kernel, 1)
    return np.einsum("ic,jc,ij,ji->c", y, y.conj(), kernel**12, effect).real


def curves(offset, x, gate):
    """One free probability series for each launch, terminal home and start."""
    det = np.repeat(c.LOWER[:, m.RECEIVERS[offset]], 5, axis=0).astype(float)
    start = gate.axes.conj().T @ x
    out = []
    for stop in STOPS:
        z = np.exp(1j*np.outer(stop+np.arange(LENGTH), np.angle(gate.phases)))
        paths = (z[:, :, None]*start).transpose(1, 0, 2).reshape(c.DIM, -1)
        p = (abs(gate.axes @ paths)**2).T @ det
        out.append(p.reshape(LENGTH, 2, 2))
    return np.array(out).transpose(2, 3, 0, 1)


def issue(rng, probability, n, success):
    """Group failed launches until n successes, then sample the terminal replies."""
    probability = np.rint(probability*UNIT)/UNIT
    success = round(float(success), 11)
    rejected = rng.negative_binomial(n, success, size=probability.shape)
    return dict(attempts=(n+rejected).tolist(), hits=rng.binomial(n, probability).tolist())


def batch(offset):
    rng = np.random.default_rng(126074+offset)
    weights, _ = scores(offset)
    x, kept, gate = m.prepare(offset)
    x /= np.sqrt(kept[-1])
    y = delayed(x, gate, weights)
    law = curves(offset, x, gate)
    out = []
    for j in range(2):
        success = kept[-1, j]
        # Coin with mean (1+score)/2. For the colour settings check that
        # both extremes of the allowed interval give the same rounded law.
        upper = (m.balance_limit()/(np.sqrt(success)-m.balance_limit()))**2
        assert round(upper*UNIT) == 0
        guard = issue(rng, np.array([(1+y[j])/2, upper, upper]), SCORE_N, success)
        charges = issue(rng, law[j], CURVE_N, success)
        out.append(dict(layout=list(m.LAYOUTS[offset][j]), settings=list(m.RECEIVERS[offset]),
                        retained=np.rint(kept[:, j]*1e11).astype(int).tolist(),
                        balance=guard, lower=charges))
    return out


def frequency(totals):
    """Estimate a frequency from one local series alone. Supply no reference angle."""
    y = np.array(totals)/CURVE_N
    k = 1+np.argmax(abs(np.fft.rfft(y))[1:])
    n = np.arange(len(y))

    def fit(theta):
        x = np.column_stack((np.ones(len(y)), np.cos(theta*n), np.sin(theta*n)))
        coeff = np.linalg.lstsq(x, y, rcond=None)[0]
        return y-x @ coeff, coeff

    step = 2*np.pi/len(y)
    result = minimize_scalar(lambda t: np.linalg.norm(fit(t)[0]),
                             bounds=((k-1)*step, min(np.pi, (k+1)*step)), method="bounded",
                             options={"xatol": 1e-11})
    if not result.success:
        raise ValueError("The local frequency search failed")
    diff, coeff = fit(result.x)
    return result.x, np.linalg.norm(coeff[1:]), max(abs(diff))


def intervals(curves, remainder=.018, half=HALF):
    """Cover every sinusoid of amplitude at most one half with the given remainder."""
    tiles = 16384
    j = np.arange(LENGTH)-(LENGTH-1)/2
    step = np.pi/tiles
    bound = half+remainder+step*np.sqrt(np.mean(j*j))/4
    y = np.array(curves, float)/CURVE_N
    y -= y.mean(axis=1, keepdims=True)
    total = np.sum(y*y, axis=1)
    keep = []
    for chunk in np.arange(tiles).reshape(-1, 512):
        angle = step*np.outer(chunk+.5, j)
        a = np.cos(angle)
        a -= a.mean(axis=1, keepdims=True)
        b = np.sin(angle)
        energy = (a @ y.T)**2/np.sum(a*a, axis=1)[:, None]
        energy += (b @ y.T)**2/np.sum(b*b, axis=1)[:, None]
        keep.append(total-energy <= LENGTH*(bound+1e-8)**2)
    result = []
    for allowed in np.vstack(keep).T:
        choices = np.flatnonzero(allowed)
        if not len(choices):
            raise ValueError("This record rejects the calibrated one-frequency description")
        result.append((choices[0]*step, (choices[-1]+1)*step))
    return np.array(result)


def inspect(row, target):
    score, w0, w1 = row["balance"]["hits"]
    if w0 or w1:
        raise ValueError("The zero-failure balance bound requires both counts to be zero")
    assert 2*LOG/SCORE_N + 2/UNIT < .0002
    low = 2*score/SCORE_N-1-SCORE_ERR
    assert low > target-.001
    fits = [frequency(v) for detector in row["lower"]["hits"] for v in detector]
    return dict(score_low=round(float(low), 7), fits=np.round(fits, 7).tolist())


def report():
    trials = [batch(o) for o in range(2)]
    checks = [[inspect(row, scores(o)[1]) for row in cases] for o, cases in enumerate(trials)]
    return dict(**c.registration(), version=replay.VERSION, stops=list(STOPS),
                score_n=SCORE_N, curve_n=CURVE_N, runs=trials, checks=checks)


if __name__ == "__main__":
    records.save("herald.json", report())
