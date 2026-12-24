"""An explicit stopped competitor when a different calibration is allowed at each reading."""
import numpy as np


def relative(first, second, length):
    """Choose a unit multiplier for second so the vector sum has the requested length."""
    denom = 2*abs(first)*abs(second)
    cosine = np.divide(length**2-abs(first)**2-abs(second)**2, denom,
                       out=np.ones_like(length), where=denom > 0)
    return np.angle(first)-np.angle(second)+np.arccos(cosine.clip(-1., 1.))


def imitate(data, p):
    """Construct two final rotations with a stopped triplet during the wait."""
    a, b, d, e, c = data['terms'].T
    return terminal(a+d, b+e, c, p)


def terminal(left, right, c, p):
    """Nearest attainable probability with any pair of final phases."""
    # Possible lengths of the first two vectors, then distances to the final one.
    low, high = abs(abs(left)-abs(right)), abs(left)+abs(right)
    distance = np.maximum(0., np.maximum(low-abs(c), abs(c)-high))
    q = np.clip(p, distance**2, (high+abs(c))**2)
    target = np.sqrt(q)
    joint = (np.maximum(low, abs(target-abs(c)))+np.minimum(high, target+abs(c)))/2
    s = relative(left, right, joint)
    pair = left+right*np.exp(1j*s)
    h = relative(pair, c, target)
    np.testing.assert_allclose(abs(pair+c*np.exp(1j*h))**2, q, rtol=0., atol=1.e-10)
    return q, s, h


def power(data, p):
    """Second-moment ceiling on power at size 0.001, conditional on these settings."""
    q, _, _ = imitate(data, p)
    if np.any((q <= 0.) | (q >= 1.) | (p < 0.) | (p > 1.)):
        raise ValueError('need an interior stopped law and valid plus probabilities')
    log_moment = np.log1p((p-q)**2/(q*(1-q))).sum()
    return dict(matched=int((p == q).sum()), log_second_moment=float(log_moment),
                power_at_one_per_thousand=float(np.exp(min(0., (np.log(.001)+log_moment)/2))))
