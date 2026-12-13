"""Identify the single-charge sweep up to one phase from two terminal banks."""

from itertools import combinations
from math import asin, ceil, log, pi, sqrt

import numpy as np
from scipy.linalg import polar

from ...research.free_records.box import cli
from . import staggered as t

TRIALS = 2**50
SEED = 202612134012
N = len(t.PATH)
# Two stops, two preparations, N^2 settings, N terminal frequencies each.
RADIUS = sqrt(log(8*N**3/0.01)/(2*TRIALS)) + N*1e-9


def native(s, positions):
    """Columns are labelled by path index, including each word's reciprocal fields."""
    ordered = np.argsort(positions)
    starts = np.eye(N)[ordered]
    return np.column_stack([s.evolve(len(s.layers), v)[ordered] for v in starts])


def launches(n):
    v = np.eye(n, dtype=complex)
    columns = list(v)
    for i, j in combinations(range(n), 2):
        columns.extend((v[i]+z*v[j])/sqrt(2) for z in (1, 1j))
    return np.column_stack(columns)


def banks(u):
    v = u @ launches(len(u))
    return np.array([abs(v)**2, abs(u @ v)**2])


def collect(prob, rng):
    """Round before multinomial sampling and keep every terminal including losses."""
    out = []
    for stop in prob:
        freq = []
        for p in stop.T:
            row = np.round(p, 9)
            peak = int(np.argmax(row))
            row[peak] += 1 - sum(row)
            # Let the largest entry absorb the sampler's final subtraction.
            order = [j for j in range(len(p)) if j != peak] + [peak]
            freq.append(rng.multinomial(TRIALS, row[order])[np.argsort(order)])
        out.append(np.array(freq).T)
    return np.array(out)


def rays(stop):
    """Fix each unknown row phase by the sharp return on its own diagonal."""
    n = len(stop)
    sharp = stop[:, :n]
    if np.min(sharp.diagonal()) <= RADIUS:
        raise ValueError("Unresolved diagonal pivot")
    rows = np.diag(np.sqrt(sharp.diagonal())).astype(complex)
    for k, (i, j) in enumerate(combinations(range(n), 2)):
        base = (sharp[:, i]+sharp[:, j])/2
        q = stop[:, n+2*k]-base - 1j*(stop[:, n+2*k+1]-base)
        rows[i, j] = q[i]/rows[i, i]
        rows[j, i] = q[j].conjugate()/rows[j, j]
    return rows


def recover(counts):
    if (counts.shape != (2, N, N*N) or counts.dtype.kind != "i"
            or np.min(counts) < 0 or np.max(counts) > TRIALS
            or not np.all(counts.sum(axis=1) == TRIALS)):
        raise ValueError("Incomplete terminal banks")
    a, b = [rays(stop/TRIALS) for stop in counts]
    cross = b @ a.conj().T
    phases = [1]
    for j in range(N-1):
        if min(abs(a[j, j+1]), abs(cross[j, j]), abs(cross[j, j+1])) <= RADIUS:
            raise ValueError("Disconnected comparison")
        ratio = (cross[j, j+1]*a[j, j]) / (cross[j, j]*a[j, j+1])
        phases.append(phases[-1]*ratio/abs(ratio))
    v, _ = polar(np.array(phases)[:, None]*a)
    residual = float(np.max(abs(banks(v)-counts/TRIALS)))
    return v, residual


def error_budget(residual):
    # Polar decompositions differ by a few last digits across LAPACK builds.
    # Round outwards before the row and path bounds amplify the residual.
    return RADIUS + ceil(1e12*residual)/1e12 + 1e-10


def spectrum(multipliers, phase):
    """Read exp(−iω) in order of increasing ω after the unique widest gap."""
    angles = np.sort(np.angle(multipliers))
    # Reverse the order of increasing multiplier argument to follow ω.
    directed = np.diff(np.r_[angles, angles[0]+2*pi])[::-1]
    gaps = np.sort(directed)
    if gaps[0] <= 2*phase:
        raise ValueError("Overlapping frequency intervals")
    margin = float(gaps[-1]-gaps[-2]-4*phase)
    if margin <= 0:
        raise ValueError("Unresolved widest gap")
    cyclic = np.roll(directed, -int(np.argmax(directed))-1)
    return dict(
        circular_spacings=gaps.tolist(),
        smallest_spacing=[float(gaps[0]-2*phase), float(gaps[0]+2*phase)],
        relative_phases=np.r_[0.0, np.cumsum(cyclic[:-1])].tolist(),
        relative_phase_error=2*phase,
        anchor_margin=margin,
    )


def certificate(v, tolerance):
    """Bound the operator distance of any compatible unitary up to a scalar."""
    def error(w):
        r = float(min(abs(w.diagonal())))
        if r*r <= tolerance:
            raise ValueError("Unresolved sharp return")
        return (sqrt(8*N-7)+1/r)*tolerance/r

    a, b = error(v), error(v @ v)
    width = 0.0
    steps = [0.0]
    for j in range(N-1):
        # The two diagonal gauges agree up to this edge error.
        step = (2*a+b)*(1/abs(v[j, j])+1/abs(v[j, j+1]))
        width += float(step)
        steps.append(width)
    distance = sqrt(N)*a + max(steps[N//2], width-steps[N//2])
    if distance >= 2:
        raise ValueError("Unresolved unitary")
    phase = 2*asin(distance/2)
    return dict(operator_error=distance, frequency_error=phase,
                **spectrum(np.linalg.eigvals(v), phase))


def read(mounted=False):
    info, links = t.wiring(mounted)
    rng = np.random.default_rng(SEED)
    panels = {}
    for background in (-1, 0):
        s, positions, _ = t.book(links, background)
        u = native(s, positions)
        raw = collect(banks(u), rng)
        v, residual = recover(raw)
        limits = certificate(v, error_budget(residual))
        unit = np.eye(N)[:, 0]
        columns = []
        for _ in range(N):
            columns.append(unit)
            unit = u @ unit
        singular = np.linalg.svd(np.column_stack(columns), compute_uv=False)
        panels[str(background)] = dict(
            fit_residual=residual, **limits, last_endpoint_singular_value=float(singular[-1]),
            sharp_returns=raw[:, t.START, t.START].tolist(),
            sign_control=float(np.max(abs(banks(v)-banks(v.conj())))),
        )
    return dict(
        release=info["release"], seed=info["seed"], manifest_sha256=info["manifest_sha256"],
        archive_sha256=info["archive_sha256"], path=list(t.PATH), stops=[6, 12],
        trials=TRIALS, sampling_seed=SEED, probability_radius=RADIUS, panels=panels,
        common_price=None, electron_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
