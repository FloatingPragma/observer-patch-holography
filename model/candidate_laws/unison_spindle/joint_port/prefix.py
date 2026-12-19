"""Predict the next sign under each ordering, conditioned on earlier weak reports."""
import numpy as np

from ...chime import ports
from ...unison_loom import reader
from .. import clock
from ..return_clock import predict
from ..return_clock.apparatus import STRENGTH


def expi(h):
    """Scaling and squaring, without using the generator's eigenvectors."""
    if np.max(np.linalg.norm(h, ord=np.inf, axis=(-2, -1))) > 16:
        raise ArithmeticError('port outside the checked range')
    small = 1j*h/32
    result = np.eye(5)
    for k in range(16, 0, -1):
        result = np.eye(5)+small @ result/k
    for _ in range(5):
        result = result @ result
    return result


def responses(station, signs, frames):
    n = len(station)
    state = np.tile(reader.RESET, (2, n, 1))
    out = np.zeros((2, len(frames), n))
    spin = predict.LOW+clock.RHO*predict.HIGH
    free = expi(-clock.LOW*spin)
    for t, (src, rest, port, z) in enumerate(frames):
        drive = z[:, None, None]*ports.H[port]
        joined = expi(drive-clock.LOW*spin)
        ordered = expi(drive) @ free
        gate = rest @ np.stack((joined, ordered))
        state = (gate @ state[:, src, :, None])[..., 0]
        if np.max(abs(np.linalg.norm(state, axis=-1)-1)) > 1.e-8:
            raise ArithmeticError('lost normalization')
        hits = np.flatnonzero(signs[t])
        v = state[:, hits]
        axis = predict.AXES[hits % 2]
        amplitude = (axis.conj()*v).sum(-1)
        sharp = station[hits]
        eta = np.where(sharp, 1., STRENGTH)
        out[:, t, hits] = (1-eta)/2+eta*abs(amplitude)**2
        # Apply the recorded branch only after forecasting both arms.
        s = signs[t, hits]
        a = np.sqrt((1+STRENGTH*s)/2)
        b = np.sqrt((1-STRENGTH*s)/2)
        w = b[:, None]*v+((a-b)*amplitude)[:, :, None]*axis
        w /= np.linalg.norm(w, axis=-1, keepdims=True)
        w[:, sharp] = reader.RESET
        state[:, hits] = w
    return out


def stability(station, signs, frames, budgets, error):
    """Track operator errors through the actual weak reads, allowing amplification."""
    radius = np.zeros(len(station))
    worst = 0.
    gain = np.sqrt((1+STRENGTH)/(1-STRENGTH))
    for t, ((src, *_), budget) in enumerate(zip(frames, budgets, strict=True)):
        radius = radius[src]+budget+1.e-10
        read = signs[t] != 0
        if np.any(read):
            worst = max(worst, radius[read].max())
        radius[read & station] = 0.
        radius[read & ~station] *= gain
    if not 0 <= worst < error:
        raise ArithmeticError('unstable conditional forecast')
    return float(worst)


def score(probs, signs, error):
    mask = signs[:probs.shape[1]] != 0
    plus = signs[:probs.shape[1]][mask] > 0
    p, q = probs[:, mask]
    actual = np.where(plus, p, 1-p).clip(error, 1-error)
    null = np.where(plus, q, 1-q).clip(0, 1)
    return dict(count=len(plus), log_test=float(np.log(actual/np.minimum(1, null+error)).sum()))
