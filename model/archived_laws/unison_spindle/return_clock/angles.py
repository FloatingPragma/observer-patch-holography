"""Cover every pair of moving phases, then compare separate stationary signs."""
import numpy as np
from scipy.special import logsumexp

from ...chime import ports
from ...unison_loom import balance, reader, seal_clock
from .. import clock
from . import predict

MAX_MOVES = 4
RISK = .001
DEPTH = 9


def spectrum(trips):
    """The density after k turns has Fourier support in [-k,k]^2."""
    k = len(trips[0].steps)
    if k > MAX_MOVES or any(not s.crossings for r in trips for s in r.steps):
        raise ValueError('require a short trip moving on every write')
    n = 2*k+1
    x = np.arange(n)*2*np.pi/n
    grid = predict.chances(trips, x[:, None], x[None, :])
    freq = np.fft.fftn(grid.reshape(-1, n, n), axes=(1, 2))/n**2
    pad = MAX_MOVES-k
    return np.pad(np.fft.fftshift(freq, axes=(1, 2)), ((0, 0), (pad, pad), (pad, pad)))


def probabilities(coef, x, y):
    i = np.arange(-MAX_MOVES, MAX_MOVES+1)
    wave = np.exp(1j*(i[:, None, None]*x+i[None, :, None]*y))
    c = coef.reshape(len(coef), -1)
    def value(w):
        return c.real @ w.real.reshape(c.shape[1], -1)-c.imag @ w.imag.reshape(c.shape[1], -1)
    return value(wave), value(wave*1j*i[:, None, None]), value(wave*1j*i[None, :, None])


def support(prob, plus, error, width):
    """Upper bound log likelihood throughout a cell by one tangent per sign."""
    p, *slopes = prob
    a = np.where(plus[:, None], p, 1-p)+error+predict.MARGIN
    if not np.all(np.isfinite(a)) or np.min(a) <= 0:
        raise ArithmeticError('unstable angle bounds')
    multiplier = np.where(plus[:, None], 1., -1.)/a
    return np.log(a).sum(0)+width*sum(abs((d*multiplier).sum(0)) for d in slopes)


def limit(grid, probability, plus):
    """Uniform mixture of whole-sample likelihoods, with no supplied angle."""
    likelihood = []
    for i in range(0, grid.shape[1], 128):
        p = probability(*grid[:, i:i+128])[0].clip(predict.MARGIN, 1-predict.MARGIN)
        likelihood.append(np.log(np.where(plus[:, None], p, 1-p)).sum(0))
    return logsumexp(np.concatenate(likelihood))-np.log(grid.shape[1])+np.log(RISK)


def intervals(index, width):
    values = np.unique(index)
    return [[float(2*v[0]*width), float(2*(v[-1]+1)*width)]
            for v in np.split(values, np.flatnonzero(np.diff(values) != 1)+1)]


def moving(coef, length, plus, depth=DEPTH):
    """Independent turns modulo 2 pi. No constraint relating the rates."""
    grid = np.indices((64, 64)).reshape(2, -1)*(2*np.pi/64)
    threshold = limit(grid, lambda x, y: probabilities(coef, x, y), plus)
    live = np.array([[0, 0]])
    for d in range(1, depth+1):
        half = np.pi/2**d
        cells = (2*live[:, None]+[[0, 0], [1, 0], [0, 1], [1, 1]]).reshape(-1, 2)
        keep = []
        error = (length[:, None]*half)**2
        for i in range(0, len(cells), 128):
            batch = cells[i:i+128]
            xy = (2*batch.T+1)*half
            value = support(probabilities(coef, *xy), plus, error, half)
            keep.append(batch[value >= threshold])
        live = np.vstack(keep)
        if not len(live):
            raise ArithmeticError('empty angle set')
    # Retain exact unions in both projections and test diagonal contact.
    return dict(signs=len(plus), cells=len(live), width=2*half,
                low=intervals(live[:, 0], half), high=intervals(live[:, 1], half),
                touches_equal=bool(np.any(abs(live[:, 0]-live[:, 1]) <= 1) or
                                   np.any(abs(live[:, 0]-live[:, 1]) == 2**depth-1)))


def owners(info, tape, mask, book, digest):
    """Private seal signs at sharp stations. No exchange after the last reset."""
    hops = seal_clock.distances(info['neighbors'])
    delay, sign = seal_clock.seal_bits(info, book, digest, hops)
    m = reader.layout(info)
    edge, direction = balance.endpoints(info)
    age = len(mask)-(mask*np.arange(1, len(mask)+1)[:, None]).max(axis=0)
    station = np.flatnonzero(np.asarray(info['ballots']) % 2 == 0)
    home = station[age[station] <= 12]
    op = np.tile(predict.I, (len(home), 12, 1, 1)).astype(complex)
    for k in range(1, min(len(mask), 12)+1):
        ids = np.flatnonzero(age[home] >= k)
        who = home[ids]
        z = (tape['lo'][-k]-tape['hi'][-k])/np.sqrt(12)
        for j in range(3):
            e = edge[who, j]
            u = reader.pulses(ports.H[m.port[e]], direction[who, j]*z[e])
            op[ids, -k] = u @ op[ids, -k]
    return local(age[home], delay[home], op, home, sign[home])


def local(age, delay, op, home, sign):
    """Coefficients of the two axes at sealing, for any trial clock."""
    exponent = age+delay
    data = np.zeros(len(home), clock.DTYPE)
    data['age'], data['plus'] = exponent, sign > 0
    v = np.tile(reader.RESET[:, None], (len(home), 1, 1))
    for k in range(op.shape[1], 0, -1):
        fixed = clock.AXIS @ v[:, :3]
        tangent = v[:, :3]-fixed
        tangent[age < k] = 0
        new = np.pad(v, ((0, 0), (0, 0), (0, 1)))
        new[:, :3, :-1] -= tangent
        new[:, :3, 1:] += tangent
        v = op[:, -k] @ new
    # During delivery the same projector repeats, with no pulses.
    fixed = (clock.AXIS @ v[:, :3])[:, 0]
    idx = np.arange(len(home))[:, None]
    powers = np.arange(v.shape[2])
    data['poly'][:, powers] = fixed/np.sqrt(2)
    data['poly'][idx, powers+delay[:, None]] += (v[:, 0]-fixed)/np.sqrt(2)
    data['high'] = v[:, 3, 0]*np.where(home % 2, -1j, 1)/np.sqrt(2)
    return data


def calibrated(mobile, at_home, spindle):
    """Compare two scalar rates under the declared internal frequency ratio."""
    slope = np.array(predict.reference(spindle))/clock.LOW
    coef, length, plus = mobile

    def moving_response(x):
        p, a, b = probabilities(coef, slope[0]*x, slope[1]*x)
        return p, slope[0]*a+slope[1]*b

    def still_response(x):
        freq = slope[0]*np.arange(at_home['poly'].shape[1])
        slow = np.exp(-1j*freq[:, None]*x)
        fast = slope[1]*at_home['age'][:, None]
        high = at_home['high'][:, None]*np.exp(-1j*fast*x)
        amp = at_home['poly'] @ slow+high
        grad = -1j*(at_home['poly'] @ (freq[:, None]*slow)+fast*high)
        return abs(amp)**2, 2*(amp.conj()*grad).real

    def scan(response, k, outcome):
        grid = np.arange(4096)[None, :]*(2*np.pi/4096)
        threshold = limit(grid, response, outcome)
        live = np.array([0])
        for depth in range(1, 17):
            half = np.pi/2**depth
            cells = (2*live[:, None]+[0, 1]).ravel()
            mid = (2*cells+1)*half
            value = support(response(mid), outcome, (slope.max()*k[:, None]*half)**2/4, half)
            live = cells[value >= threshold]
            if not len(live):
                raise ArithmeticError('empty calibrated set')
        return dict(signs=len(outcome), intervals=intervals(live, half))
    return dict(moving=scan(moving_response, length, plus),
                local=scan(still_response, at_home['age'], at_home['plus']))
