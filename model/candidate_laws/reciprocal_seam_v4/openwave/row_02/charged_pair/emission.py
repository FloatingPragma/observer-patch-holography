"""What the recorded double opening emits, using terminal comparisons only."""

from math import asin, log, pi, sqrt, tau

import numpy as np

from ....research.free_records.box import cli
from . import guide, meter, modes, weigh

# The angular window and polynomial were chosen after exploring ideal moments.
# test_emission.py verifies the pointwise inequality over the entire circle.
COS = np.array([-2976899, -5347972, -3811237, -1807487, 187461, 1801602, 2791439,
                3052429, 2653413, 1846392, 983745, 356551, 61268])
SIN = np.array([259694, 370111, 356051, 285631, 178207, 0,
                -256088, -508749, -627613, -544220, -321295, -104376])
DEGREE = len(SIN)
HALF = .01
TRIALS = 2**46
SEED = 49274926
# Fields, recorded directions, delays, settings, ports.
BANKS = 2*2*(DEGREE+1)*2*2
ERROR = sqrt(log(2*BANKS/.01)/(2*TRIALS)) + 1e-9
APERTURE = np.arange(72, 124)
SIZE = len(APERTURE)//2
X = guide.X
PITCH = .004


def align(device, raw):
    """Move the calendar origin back four aligned sweeps in the terminal analyser."""
    v = device.align(raw)
    for _ in range(4):
        for start in (1, 0):
            guide.drift(v, -1.25*device.price)
            guide.turn(v, np.arange(start, guide.N-1, 2), device.d, device.g, inverse=True)
            guide.drift(v, -1.25*device.price)
    return v


def flight(device, raw, returns=None):
    """Separate stops of the registered five-count sweep. No input alignment."""
    v = raw.copy()
    for n in range(DEGREE+1):
        if returns is not None:
            returns.append(float(abs(np.vdot(raw, v))**2))
        z = align(device, v)
        block = z[np.ix_(APERTURE, APERTURE)]
        assert abs(np.linalg.norm(block)-1) < 1e-11
        yield block
        if n < DEGREE:
            device.advance(v)


def signal(block, k):
    """Fold lower position and relative displacement into a terminal comparison."""
    x, y = np.nonzero(~np.eye(len(block), dtype=bool))
    r = np.zeros((2, len(modes.OFFSETS)), complex)
    phase = np.exp(-1j*k*((APERTURE[x]-X)//2))
    np.add.at(r, (x % 2, y-x+modes.REACH-(y > x)), block[x, y]*phase)
    return r


def reference(blocks, f):
    """The same opening supplies the uniform neutral-order amplitude."""
    ref, phase = modes.reference(f)
    ray = ref[X:X+2, guide.DISTANT]*guide.CELLS*sqrt(2)
    beta = [np.vdot(ray, b.sum(axis=1).reshape(SIZE, 2).sum(axis=0))
            / sqrt(SIZE*(len(APERTURE)-1)) for b in blocks]
    return np.array(beta), phase


def moments(blocks, beta, rng):
    """A fair choice between the two detector pitches, without a mode filter."""
    local = blocks[0][X-APERTURE[0]:X-APERTURE[0]+2, X-APERTURE[0]:X-APERTURE[0]+2]
    pair = np.array([local[0, 1], local[1, 0]])
    assert abs(np.linalg.norm(pair)-1) < 1e-11
    banks = []
    for block, b in zip(blocks, beta, strict=True):
        contacts = np.array([np.diag(block, 1)[::2], np.diag(block, -1)[::2]])
        amplitudes = pair.conj() @ contacts / sqrt(SIZE)
        ports = []
        for k in (pi-HALF/sqrt(3), pi+HALF/sqrt(3)):
            a = amplitudes @ np.exp(-1j*k*((APERTURE[::2]-X)//2))
            ports.append(weigh.ports(a, b))
        rates = np.mean(ports, axis=0)
        assert np.all(rates.sum(axis=1) <= 1)
        banks.append(rng.binomial(TRIALS, rates.round(10)).ravel().tolist())
    return banks


def witness(banks, centre):
    """Lower bound the spectral weight averaged over a finite pitch interval."""
    data = np.asarray(banks)
    if (data.shape != (DEGREE+1, 4) or data.dtype.kind not in "iu"
            or np.any(data < 0) or np.any(data > TRIALS)):
        raise ValueError("Invalid binary counts")
    a, b, c, d = data.astype(float).T/TRIALS
    z = a-b + 1j*(c-d)
    eps = 2*sqrt(2)*ERROR
    if abs(z[0]) <= eps:
        raise ValueError("Unresolved reference")
    n = np.arange(1, DEGREE+1)
    ratios = (z[1:]/z[0])*np.exp(1j*centre*n)
    # The true ratio has modulus at most one. Bound both complex errors.
    coef = (abs(COS[1:])+abs(SIN))/1e6
    statistical = 2*eps/abs(z[0])*sum(coef)
    integration = HALF**4*(1/5+1/9)*sum(coef*n**4)/24
    score = (COS[0]+COS[1:] @ ratios.real+SIN @ ratios.imag)/1e6
    return dict(score=float(score), sampling=float(statistical),
                quadrature=float(integration), lower=float(score-statistical-integration-1e-6))


def terminal_lines(f):
    """Reuse the two independent detector shapes. No frequency enters the inversion."""
    for h in (0, -PITCH, PITCH):
        k = pi+h
        pair = []
        for v in modes.candidates(f, k):
            shape = np.array([v[j, j+modes.OFFSETS] for j in (X, X+1)])*sqrt(guide.CELLS)
            assert abs(np.linalg.norm(shape)-1) < 1e-11
            pair.append(shape)
        yield k, pair


def line(blocks, beta, k, shape):
    """Three terminal tests of a component of the original launch."""
    reports = []
    for n in (0, 1, DEGREE):
        a = np.vdot(shape, signal(blocks[n], k))/sqrt(SIZE)
        ports = np.round(weigh.ports(a, beta[n]), 10)
        z, _ = meter.fringe(ports)
        reports.append([float(round(abs(a)**2, 10)), z.real, z.imag])
    return reports


def price(reports):
    """Use one sweep to unwrap the independent twelve-sweep reading."""
    eps = 2*sqrt(2)*meter.EPS
    z = [complex(x, y) for _, x, y in reports]
    if min(map(abs, z)) <= eps:
        raise ValueError("Unresolved spectral port")
    short, long = [-np.angle(t/z[0]) for t in z[1:]]
    error = [asin(eps/abs(t)) for t in z]
    radius = error[0]+error[1]+1e-10
    late = error[0]+error[2]+1e-10
    if abs(short)+radius >= pi or DEGREE*radius+late >= pi:
        raise ValueError("Ambiguous clock")
    unwrapped = long+tau*round((DEGREE*short-long)/tau)
    if abs(unwrapped-DEGREE*short) > DEGREE*radius+late:
        raise ValueError("Incompatible clock stops")
    return meter.iv.mpf([(unwrapped-late)/DEGREE, (unwrapped+late)/DEGREE])


def response(blocks, beta, detectors):
    rows = []
    for j in (0, 1):
        reports = [line(blocks, beta, k, pair[j]) for k, pair in detectors]
        rest, left, right = map(price, reports)
        change = left+right-2*rest
        if change.a <= 0 <= change.b:
            raise ValueError("Unresolved second difference")
        rows.append(dict(ports=reports, rest=meter.bounds(rest),
                         inertia=meter.bounds(PITCH**2/change)))
    return rows


def read(mounted=False):
    chart, _ = guide.wiring(mounted)
    assert len(chart["layers"]) == 5
    rng = np.random.default_rng(SEED)
    panels = []
    for f in (-1, 0):
        device = guide.Guide(chart["layers"], f)
        source = weigh.strict(f)
        detectors = list(terminal_lines(f))
        marked = []
        for i in (0, 1):
            # Record the lower's side with both collar outcomes retained.
            assert abs(abs(source[X+i, X+1-i])**2-.5) < 1e-14
            raw = np.zeros_like(source)
            raw[X+i, X+1-i] = 1
            returns = []
            blocks = list(flight(device, raw, returns))
            beta, zero = reference(blocks, f)
            banks = moments(blocks, beta, rng)
            centre = 5*guide.increment(f)/2 - zero
            marked.append(dict(lower=chart["holders"][X+i], yes=banks,
                               original_pair=returns, certificate=witness(banks, centre),
                               components=response(blocks, beta, detectors)))
        # Retain the unmarked opening as an independent control.
        first = next(flight(device, source))
        k, shapes = detectors[0]
        unmarked = [float(abs(np.vdot(t, signal(first, k)))**2/SIZE) for t in shapes]
        lower = sum(r["certificate"]["lower"] for r in marked)*HALF/(2*pi)
        panels.append(dict(field=f, marked=marked, unmarked_at_rest=unmarked,
                           full_launch_weight_lower=lower))
    return dict(release=chart["release"], level=chart["level"], seed=chart["seed"],
                manifest_sha256=chart["manifest_sha256"],
                archive_sha256=chart["archive_sha256"], source=chart["holders"][X:X+2],
                counts_per_sweep=5, sampling_seed=SEED, trials=TRIALS, frequency_error=ERROR,
                panels=panels, electron_rest_energy=None)


if __name__ == "__main__":
    cli(read, __file__)
