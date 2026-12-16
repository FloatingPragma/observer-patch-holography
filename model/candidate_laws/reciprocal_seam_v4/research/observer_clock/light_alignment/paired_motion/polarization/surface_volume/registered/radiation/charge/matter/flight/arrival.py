"""One-contact spectroscopy forecasts the return to a translated pattern."""

from math import comb, pi

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from .... import read
from ... import geometry
from .. import plane, ring

HOME_BAND = (0., .024)
FLIGHT_BAND = {3: (1., 1.70), 4: (1., 1.59)}
SETTINGS = ((0, 1, 1), (0, 1, -1), (1, 1, 1), (1, 1, -1),
            (1, -1, 1), (1, -1, -1), (1, 1, 0))


def bands(n, work):
    return tuple((work > start) & (work < stop)
                 for start, stop in (HOME_BAND, FLIGHT_BAND[n]))


def injection(n, q, rail, initial):
    """Amplitude after a transfer at any one of the sites. Columns label sites."""
    eye = sparse.eye(comb(2*n, n))
    result = []
    for j in range(n):
        change = ring.add(2*n, n if q == 1 else n-1, n*rail+j)
        transfer = sparse.kron(change if q == 1 else change.T, eye)
        result.append(transfer @ initial)
    return np.column_stack(result)


def scan(n, q, energy, initial):
    """Real-space calibration with no momentum labels and a separate charge sector."""
    k, costs = ring.components(n, (n+q, n), 1)
    levels, vectors = ring.diagonalize(k, costs, plane.KAPPA, 18)
    work = levels-energy
    home, flight = bands(n, work)
    if (home.sum(), flight.sum()) != (1, 12) or work[-1] < FLIGHT_BAND[n][1]:
        raise ArithmeticError("Check both pass bands, including reflected modes")
    h = k+sparse.diags(plane.KAPPA*costs-energy, format="csr")
    return h, work, vectors, [injection(n, q, i, initial) for i in (0, 1)]


def local(n, work, modes, sources):
    """Instrument at the first contact. Coalesce indistinguishable energy bins."""
    home, flight = bands(n, work)
    keep = home | flight
    local_source = sources[:, 0]
    occupied = local_source @ local_source
    rates = (modes[:, keep].T @ local_source)**2
    bins, index = np.unique(np.rint(work[keep]/plane.WORK_BIN), return_inverse=True)
    visible = np.bincount(index, weights=rates)
    outside = occupied-visible.sum()
    if min(outside, 1-occupied) < -1e-10:
        raise ArithmeticError("Inconsistent local scan")
    return bins*plane.WORK_BIN, np.r_[visible, max(outside, 0), max(1-occupied, 0)]


def forecast(n, bins, counts, setting):
    """No fitted velocity. Each opposite pair has equal weight on a real port."""
    time, sign, offset = setting
    home, flight = bands(n, bins)
    phase = np.exp(2j*pi*sign*offset/n)
    coeff = n*(home+.5*phase*flight)/2
    width = read.ERROR/2
    seen = counts[:-2]/read.TRIALS
    amp = (coeff*np.exp(-1j*time*bins)) @ seen
    # At most one resting level and twelve travelling states. This also covers
    # bins with no observed events, whose energy the detector cannot identify.
    error = n/2*(7*width+time*plane.WORK_BIN/2)
    return abs(amp)**2, (2*abs(amp)+error)*error


def dispersion(n, energies, counts, speed2):
    """Compare every resolved line, including satellites, to the depth clocks."""
    home, flight = bands(n, energies)
    if not (home.sum() == 1 and counts[:-2][home][0]/read.TRIALS > read.ERROR/2):
        raise ValueError("No resolved resting signal")
    resolved = energies[flight & (counts[:-2]/read.TRIALS > read.ERROR/2)]
    if not len(resolved):
        raise ValueError("No resolved travelling signal")
    pad = np.array([-.5, .5])*plane.WORK_BIN
    difference = (resolved[:, None]+pad)**2-(energies[home][0]-pad)**2
    bare = 2*np.sqrt(speed2)*np.sin(pi/n)
    field = 4*np.arcsin(bare/4)
    return dict(lines=resolved, field=difference-field[::-1]**2,
                bare=difference-bare[::-1]**2)


def propagate(n, h, work, modes, sources, setting):
    """Coherent input and translated analyser, with and without work selection."""
    time, sign, offset = setting
    theta = 2*pi*sign/n
    uniform = sources.sum(axis=1)/np.sqrt(n)
    moving = sources @ np.exp(1j*theta*np.arange(n))/np.sqrt(n)
    home, flight = bands(n, work)
    # A real spectral projector retains both travelling directions.
    filtered = sum(modes[:, mask] @ (modes[:, mask].T @ state)
                   for mask, state in ((home, uniform), (flight, moving)))
    launched = (uniform+moving)/np.sqrt(2)
    target = (uniform+np.exp(-1j*offset*theta)*moving)/np.sqrt(2)
    selected = filtered/np.sqrt(2)
    paths = np.column_stack((launched, selected))
    after = expm_multiply(-1j*time*h, paths) if time else paths
    raw, accepted = abs(target.conj() @ after)**2
    return dict(raw=raw, accepted=accepted, blocked=1-np.vdot(launched, launched).real,
                outside=np.vdot(launched, launched).real-np.vdot(selected, selected).real,
                failed_return=np.vdot(selected, selected).real-accepted)


def solve(n):
    k, cost = ring.components(n, (n, n), 1)
    values, states = ring.diagonalize(k, cost, plane.KAPPA, 2)
    generators = {home: np.random.default_rng([2026120202, home, 53-n])
                  for home in geometry.HOMES}
    result = {}
    for q in (1, -1):
        matrix, work, modes, ports = scan(n, q, values[0], states[:, 0])
        for rail, source in enumerate(ports):
            bins, rates = local(n, work, modes, source)
            settings = {s: propagate(n, matrix, work, modes, source, s) for s in SETTINGS}
            records = {}
            for home, rng in generators.items():
                counts = rng.multinomial(read.TRIALS, rates)
                trials = {}
                for s in SETTINGS:
                    expected, error = forecast(n, bins, counts, s)
                    seen = rng.binomial(read.TRIALS, settings[s]["accepted"])/read.TRIALS
                    trials[s] = dict(seen=seen, forecast=expected,
                                     radius=error+read.ERROR/2)
                records[home] = dict(scan=counts, returns=trials)
            result[q, rail] = dict(bins=bins, rates=rates, paths=settings, records=records)
    return result


if __name__ == "__main__":
    for length in (4, 3):
        data = solve(length)
        for key, row in data.items():
            first = row["paths"][1, 1, 1]
            second = row["paths"][1, 1, -1]
            print(length, key, row["bins"], row["rates"])
            print("arrival", first["accepted"], second["accepted"],
                  "unfiltered", first["raw"], second["raw"])
            for home, record in row["records"].items():
                trials = list(record["returns"].values())
                print(home, max(abs(t["seen"]-t["forecast"]) for t in trials),
                      max(t["radius"] for t in trials))
