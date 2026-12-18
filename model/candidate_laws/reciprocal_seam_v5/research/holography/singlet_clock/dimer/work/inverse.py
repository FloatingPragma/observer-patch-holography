"""Only calibrated reference fields, binary occupancy and exchange signs enter this reader."""

import numpy as np

COPIES = 2**50
MAX_LISTS = 360
MAX_QUESTIONS = 200_000
SLACK = 1e-8


def allowance(n=COPIES):
    return np.sqrt(np.log(2*MAX_QUESTIONS/.01)/(2*n))+SLACK


def evidence(bank):
    """One sender-side reading per internal path cut. Exclude all final receivers."""
    n = len(bank["local"])
    f = np.array(bank["reference"][:n])
    dp = (np.array(bank["local"])-bank["start"][:n])/COPIES
    b = (np.array(bank["before"][:n])-bank["after"][:n])/COPIES
    return f, dp, b


def candidates(*banks, error=None):
    """Keep all signed integer charges and positive whole dates fitting each cut interval."""
    if error is None:
        error = allowance()
    f, dp, b = (np.concatenate(a) for a in zip(*(evidence(bank) for bank in banks), strict=True))
    # d is the link increment for a passage away from the root, opposite to the charge.
    # A resolved binary change bounds |d+f| by completing the square.
    i = np.argmax(abs(dp))
    movement = abs(dp[i])-2*error
    if movement <= 0:
        return None
    scale = 54*np.pi
    radius = np.sqrt(f[i]**2+scale*MAX_LISTS*(abs(b[i])+2*error)/movement)
    bound = int(np.ceil(abs(f[i])+radius))+1
    d = np.r_[np.arange(-bound, 0), np.arange(1, bound+1)]
    lower, upper = np.ones(len(d)), np.full(len(d), float(MAX_LISTS))
    # L <= t * (b+2e) and U >= t * (b-2e) for the signed left interval [L,U].
    for field, p, sign in zip(f, dp, b, strict=True):
        k = d*(d+2*field)/scale
        lo, hi = k*p-2*error*abs(k), k*p+2*error*abs(k)
        # Discard only if the two intervals are disjoint at the proposed date.
        for value, slope in ((lo, sign+2*error), (-hi, -sign+2*error)):
            if slope > 0:
                lower = np.maximum(lower, value/slope)
            elif slope < 0:
                upper = np.minimum(upper, value/slope)
            else:
                upper[value > 0] = 0
    return {(int(-j), t) for j, a, z in zip(d, lower, upper, strict=True)
            if a <= z+1e-8
            for t in range(int(np.ceil(a-1e-8)), int(np.floor(z+1e-8))+1)}


def locate(parents, bank, charge, lists):
    """Reconstruct every home without final occupancy, field or date-key data."""
    f = np.asarray(bank["reference"])
    k = charge*(charge-2*f)/18
    if np.any(k == 0):
        raise ValueError("A cut with zero work contrast leaves its occupation unresolved")
    b = (np.array(bank["before"])-bank["after"])/COPIES
    work = 3*np.pi*lists*b
    dw = 6*np.pi*lists*allowance()
    tail = np.array(bank["start"])/COPIES+work/k
    spread = allowance()+dw/abs(k)
    centre, width = np.r_[1., tail], np.r_[0., spread]
    np.add.at(centre, np.asarray(parents), -tail)
    np.add.at(width, np.asarray(parents), spread)
    return centre, width, work.sum(), len(k)*dw
