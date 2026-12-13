"""What recoils when an actual upper and lower exchange on the 024 aperture?"""

from itertools import product
import json
from math import log, pi, sqrt

import numpy as np
from scipy.sparse import csr_matrix, diags, kron
from scipy.sparse.linalg import expm_multiply

from . import weak_sector as s

SEED = 79044661258311
TRIALS = 2**59
COLLISIONS = 2**47
WAIT = 2**-13
WORDS = [(l, u) for l, u in product(range(6), repeat=2) if l != u]
START = (0, 1)
TARGETS = ((3, 0), (1, 4), (1, 5), (1, 2), (1, 0))
SETTINGS = ((1., 1.), (.5, .5), (1., 0.))
LABELS = np.array([(np.sin(2*pi*k/3), np.sin(pi*j/3), np.sin(2*pi*j/3))
                   for k, j in product(range(3), range(6))])


def shifts():
    """Forward L into a vacancy, L into U, and U into a vacancy."""
    lower, contact, upper = [np.zeros((30, 30)) for _ in range(3)]
    for i, (l, u) in enumerate(WORDS):
        a, b = (l+1) % 6, (u+1) % 6
        if a == u:
            contact[WORDS.index((u, l)), i] = 1
        else:
            lower[WORDS.index((a, u)), i] = 1
        if b != l:
            upper[WORDS.index((l, b)), i] = 1
    return lower, contact, upper


def operators(gain, swap, degree=s.DEGREE):
    n = degree+1
    shift = s.displacement(s.Z, degree)
    lv, lu, uv = shifts()
    hops = gain*lv+swap*lu+uv
    diag = (hops+hops.T).sum(axis=1)/2+np.array(
        [s.EVEN if l % 2 == 0 else s.ODD for l, _ in WORDS])-2
    exchange = kron(csr_matrix(swap*lu), shift, format="csr")
    lower = kron(csr_matrix(gain*lv), shift, format="csr")+exchange
    upper = kron(csr_matrix(uv), np.eye(n), format="csr")
    h = diags(np.repeat(diag, n)+s.NU*np.tile(np.arange(n), 30))
    moves = lower+upper
    h = h-(moves+moves.T)/2
    cross = .5j*(exchange-exchange.T)
    currents = (.5j*(lower-lower.T), .5j*(upper-upper.T)-cross, cross)
    return h, currents


def launches(degree=s.DEGREE):
    n = degree+1
    a = np.eye(30*n)[0]
    pulse = s.displacement(s.Z, degree)[:, 0]
    pulse /= np.linalg.norm(pulse)
    return np.array([(a+sign*np.kron(np.eye(30)[WORDS.index(target)], pulse))/sqrt(2)
                     for target in TARGETS for sign in (-1, 1)]).T


def labels(x):
    """Both translation scores on every outcome. The occupied diagonal stays empty."""
    rows = np.zeros((2, 3, 6, len(x)//30), complex)
    for (l, u), word in zip(WORDS, x.reshape(30, -1), strict=True):
        rows[l % 2, l//2, u] = word
    amp = np.fft.fftn(rows, axes=(1, 2), norm="ortho")
    return (abs(amp)**2).sum(axis=(0, 3)).ravel()


def signed(rng, value):
    if abs(value) > 1+1e-12:
        raise ArithmeticError("Invalid pointer probability")
    n = int(rng.binomial(TRIALS, np.clip((1+value)/2, 0., 1.)))
    return [TRIALS-n, n]


def sample(rng, h, currents):
    x = launches()
    d = x
    for limit in bounds():
        d = h@d
        if np.max(np.linalg.norm(d, axis=0)) > limit:
            raise ArithmeticError("Projected derivative bound failed")
    out = []
    for y in expm_multiply(-1j*WAIT*h, x).T:
        p = labels(y)
        if abs(p.sum()-1) > 1e-12:
            raise ArithmeticError("Missing position or field outcomes")
        out.append(dict(labels=rng.multinomial(TRIALS, p).tolist(),
                        currents=[signed(rng, np.vdot(y, j@y).real) for j in currents]))
    return out


def bounds():
    """Norm bounds for the first three powers of the centered full generator."""
    limit = sqrt(2)
    for k in range(3):
        a = (k+1)*s.Z
        limit *= 4+s.NU*(k+a*a+a*(sqrt(k)+sqrt(k+1)))
        yield limit


def radius():
    a, b, d = bounds()
    third = 2*d+6*a*b
    # Compare both projected and exact finite waits with their initial slopes,
    # then transfer the exact finite wait to the derivative.
    return (sign_error()/WAIT+3*third*WAIT**2/6+1e-10)


def sign_error():
    return sqrt(2*log(1024/.01)/TRIALS)+1e-11


def decode(bank):
    values = []
    for row in bank:
        if sum(row["labels"]) != TRIALS or any(sum(z) != TRIALS for z in row["currents"]):
            raise ValueError("Incomplete outcome counts")
        scores = np.array(row["labels"])@LABELS
        currents = [b-a for a, b in row["currents"]]
        values.append(np.r_[scores, currents]/TRIALS)
    values = np.asarray(values).reshape(5, 2, 6)
    return (values[:, 1]-values[:, 0])/(2*WAIT)


def ratio(row, error):
    a, b = row[3:5]
    if abs(a) <= error:
        return None
    values = [-(b+j*error)/(a+i*error) for i, j in product((-1, 1), repeat=2)]
    return [float(min(values)), float(max(values))]


def comparison(bank):
    data = decode(bank)
    err = radius()
    least = np.linalg.svd(data[:, :5], compute_uv=False)[-1]
    return dict(slopes=data.tolist(), error=err, singular_floor=float(least-5*err),
                ratios=[ratio(row, err) for row in data])


def neutral(rng):
    """Calibrate each free upper wave after parking the lower outside the ring."""
    move = np.roll(np.eye(6), 1, axis=0)
    out = []
    for j in range(6):
        x = np.exp(1j*pi*j*np.arange(6)/3)/sqrt(6)
        z = np.vdot(x, move@x)
        out.append([signed(rng, z.real), signed(rng, -z.imag)])
    return out


def incoming(label):
    """Even L at label zero, odd U in a three-position travelling wave."""
    return np.array([np.exp(2j*pi*label*(u//2)/3)/3 if l % 2 == 0 and u % 2 else 0
                     for l, u in WORDS])


def collision_interval(n):
    """Bracket the initial transfer amplitude per exposure from a rare outcome."""
    a = log(1024/.01)
    lo = max(0., n-sqrt(2*n*a))/COLLISIONS
    hi = (n+a+sqrt(a*a+2*n*a))/COLLISIONS
    # Nine equal terms instead of two. Use the same norm recursion.
    error = 3/sqrt(2)*list(bounds())[1]*WAIT/2+1e-8
    return [max(0., sqrt(lo)/WAIT-error), sqrt(hi)/WAIT+error]


def collisions(rng, h):
    """Flip both parities, read two separate labels and retain every miss."""
    vacuum = np.eye(s.DEGREE+1)[0]
    x = np.stack([np.kron(incoming(j), vacuum) for j in range(3)]).T
    if np.max(np.linalg.norm(h@(h@x), axis=0)) > 3/sqrt(2)*list(bounds())[1]:
        raise ArithmeticError("Projected two-hop bound failed")
    out = []
    for label, y in enumerate(expm_multiply(-1j*WAIT*h, x).T):
        pos = np.array([WORDS.index((l, u))
                        for l, u in product((1, 3, 5), (0, 2, 4))])
        block = y.reshape(30, -1)[pos].reshape(3, 3, -1)
        p = (abs(np.fft.fftn(block, axes=(0, 1), norm="ortho"))**2).sum(axis=2)
        counts = rng.multinomial(COLLISIONS, np.r_[p.ravel(), 1-p.sum()])
        outcomes = [collision_interval(int(counts[3*k+(label-k) % 3])) for k in range(3)]
        out.append(dict(label=label, counts=counts.tolist(), amplitudes=outcomes))
    return out


def run():
    rng = np.random.default_rng(SEED)
    controls = neutral(rng)
    runs = []
    for gain, swap in SETTINGS:
        h, currents = operators(gain, swap)
        records = sample(rng, h, currents)
        runs.append(dict(gain=gain, swap=swap, records=records,
                         collisions=collisions(rng, h), **comparison(records)))
    return dict(**s.source(), seed=SEED, trials=TRIALS, pairs=COLLISIONS, wait=WAIT,
                controls=controls, runs=runs)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
