"""Spectral comparison of the moving guide with one optical face restored."""

from fractions import Fraction as F
import json
from math import sqrt

import numpy as np
from scipy.linalg import eigh

from . import alternating_source as fixed, band_edge, circuit, native_arm, optical_return as light

N = len(fixed.PATH)
LEFT, MIDDLE, RIGHT = 32, 33, 34
SITES = (LEFT, MIDDLE, RIGHT)
NU = light.NU
ALPHA = sqrt(1/(24*light.OMEGA))


def profile(changes):
    """Remove only the component around the new face, at each charged position."""
    records = []
    if changes:
        path, _ = native_arm.source()
        edges, _, original, _, _ = native_arm.plan()
        launch = native_arm.launches()[0].labels
    else:
        path, arms = fixed.source()
        edges = fixed.links(path, arms)
        launch = fixed.preparation(path, arms)
    for position in path:
        word = {**launch, **dict.fromkeys(path, fixed.U), position: fixed.L}
        f = native_arm.cuts(edges, original, word) if changes else fixed.field(edges, word)
        curl = sum(f.get((i, j), 0)-f.get((j, i), 0) for i, j in light.RIM)
        # Subtract the projection on the six-link boundary.
        cost = (sum(x*x for x in f.values())-F(curl*curl, 6))/36
        records.append((curl, cost))
    return tuple(records)


def blocks(changes, modes, gain=1., alpha=ALPHA):
    """Exact compression and the Gram matrix of all omitted hops."""
    if modes < 1:
        raise ValueError("Keep at least the loop vacuum.")
    v = [cost for _, cost in profile(changes)]
    v = np.array([float(x-min(v)) for x in v])
    swap = circuit.one_mode(alpha, modes-1)
    twice = circuit.one_mode(2*alpha, modes-1)
    a = np.eye(N, k=-1)
    bare = gain/2*(np.diag(a.sum(axis=1)+a.sum(axis=0))-a-a.T)
    h = np.kron(bare+np.diag(v), np.eye(modes))+np.diag(np.tile(NU*np.arange(modes), N))
    cut = [slice(k*modes, (k+1)*modes) for k in SITES]
    for first, last in zip(cut, cut[1:]):
        h[last, first] = -gain/2*swap
        h[first, last] = -gain/2*swap.T
    i = np.eye(modes)
    loss = np.zeros_like(h)
    l, m, r = cut
    loss[l, l] = i-swap.T @ swap
    loss[r, r] = i-swap @ swap.T
    loss[m, m] = 2*i-swap.T @ swap-swap @ swap.T
    loss[r, l] = twice-swap @ swap
    loss[l, r] = loss[r, l].T
    return h, (gain/2)**2*loss, max(v)+2*gain


def bounds(changes, modes=6, gain=1., alpha=ALPHA):
    """Ordered eigenvalue bounds with no photon ceiling on the full generator."""
    h, loss, roof = blocks(changes, modes, gain, alpha)
    if NU <= roof:
        raise ValueError("This trial subspace does not separate the 66 lines.")
    lo = eigh(h-loss/(modes*NU-roof), subset_by_index=[0, N-1], eigvals_only=True)
    hi = eigh(h, subset_by_index=[0, N-1], eigvals_only=True)
    if np.min(hi-lo) < -1e-10:
        raise ArithmeticError("Inverted Schur bracket.")
    return lo-1e-10, hi+1e-10


def vacuum_acceptance(changes):
    """Probability of zero photons after sharp transport, before the release."""
    phase = np.exp(-1j*light.THETA)
    origins = []
    if changes:
        for branch in native_arm.launches():
            beta = 0j
            for record, _ in branch.steps:
                if record:
                    i, j, prior, after = record
                    direction = int((i, j) in light.RIM)-int((j, i) in light.RIM)
                    beta += (after-prior)*direction*ALPHA/3
                beta *= phase
            origins.append(phase*beta)  # correct to first site, or wait once
    else:
        origins = [0j, 0j]  # the two entrance bookings miss the rim
    np.testing.assert_allclose(*origins, atol=1e-14)
    out = []
    beta = origins[0]
    for j in range(N):
        if j:
            beta = phase*(beta+(ALPHA if j in (MIDDLE, RIGHT) else 0))
        out.append(float(np.exp(-abs(beta)**2)))
    return out


def visibility(changes):
    """Worst-case high-frequency contamination of a uniform vacuum bank."""
    from . import band_clock as clock

    a, loss, roof = blocks(changes, 1)
    resolvent = np.linalg.inv(NU*np.eye(N)-a)
    tail = float(np.trace(resolvent @ loss @ resolvent))/N
    power = 1/(1+np.linalg.eigvalsh(loss)[-1]/(NU-roof)**2)
    if not (tail < .00033 and power > .92):
        raise ArithmeticError("Unresolved oscillator aliases.")
    # Use looser bounds than the computed margins.
    null = .00033+1/(4*clock.RADIUS**2)
    peak = .92*4/(N*np.pi**2)
    q = clock.CUT/clock.SHOTS

    def failure(p):
        return np.exp(-clock.SHOTS*(q*np.log(q/p)+(1-q)*np.log((1-q)/(1-p))))

    error = clock.TICKS*failure(null)+N*failure(peak)
    if not null < q < peak or error > .005:
        raise ArithmeticError("Clock cannot resolve all lines.")
    return dict(high_power=tail, min_vacuum=float(power), failure=float(error))


def compare(changes):
    """Check the old common-centre implication without fitting any new parameters."""
    from . import band_clock as clock

    lo, hi = bounds(changes)
    err = 2*np.pi*clock.RADIUS/(clock.TICKS*clock.STEP)
    if np.min(lo[1:]-hi[:-1]) <= 4*err:
        raise ArithmeticError("Clock bins may merge.")
    pairs = [(N//2-r, N//2+r) for r in (1, 2)]
    centers = [[float((lo[a]+lo[b])/2), float((hi[a]+hi[b])/2)] for a, b in pairs]
    diff = max(centers[0][0]-centers[1][1], centers[1][0]-centers[0][1])
    if diff <= 4*err:
        raise ArithmeticError("The paired-midpoint test does not discriminate.")
    frozen, frozen_hi = bounds(changes, modes=1, alpha=0.)
    effect = np.maximum(lo-frozen_hi, frozen-hi)
    # Differences of two measured lines eliminate a common shift.
    shift = lo-frozen_hi
    reverse = frozen-hi
    pair = int(shift.argmax()), int(reverse.argmax())
    span = float(shift[pair[0]]+reverse[pair[1]])
    if span <= 4*err:
        raise ArithmeticError("The static control survives at this resolution.")
    charged = profile(changes)
    return dict(changes=changes, discharge=[(r, str(v)) for r, v in charged[LEFT:RIGHT+1]],
                minimum_acceptance=min(vacuum_acceptance(changes)), visibility=visibility(changes),
                clock_radius=float(err), widths=float(max(hi-lo)), centers=centers,
                separation=diff, measured_lines=hi.tolist(), static_control_indices=pair,
                largest_change=float(effect.max()), gap_difference=span)


def run():
    light.threshold()
    return [compare(case) for case in (True, False)]


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
