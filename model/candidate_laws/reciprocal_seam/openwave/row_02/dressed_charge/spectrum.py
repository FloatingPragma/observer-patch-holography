"""Two charged positions with the entire radiative field on the enrolled sphere."""

from itertools import combinations_with_replacement
from math import exp, log, pi, remainder, sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

from .field import H


def fock_shell(modes, degree):
    """Canonical sorted lists of excited mode indices, including repetitions."""
    return list(combinations_with_replacement(range(modes), degree))


def creation(source, target, coupling):
    """Map one total-occupation shell into the next, including boson multiplicities."""
    lookup = {state: k for k, state in enumerate(source)}
    rows, cols, values = [], [], []
    for row, state in enumerate(target):
        for i, mode in enumerate(state):
            if i and state[i-1] == mode:
                continue
            rows.append(row)
            cols.append(lookup[state[:i] + state[i+1:]])
            values.append(coupling[mode]*sqrt(state.count(mode)))
    return sparse.csr_matrix((values, (rows, cols)), shape=(len(target), len(source)))


def projected(frequencies, displacement, bias, gain, degree):
    """Represent the two-word Hamiltonian in the midpoint displacement frame."""
    if degree < 1 or gain < 0 or min(frequencies) <= 0:
        raise ValueError("Expected positive frequencies, positive cutoff and nonnegative gain.")
    modes = len(frequencies)
    shells = [fock_shell(modes, n) for n in range(degree+1)]
    sizes = [len(shell) for shell in shells]
    starts = np.cumsum([0, *sizes])
    diagonal = np.array([sum(frequencies[i] for i in word) for shell in shells for word in shell])
    coupling = frequencies * displacement / 2
    up = []
    for n in range(degree):
        up.append(creation(shells[n], shells[n+1], coupling))
    raising = sparse.block_diag(up, format="coo")
    raising = sparse.csr_matrix((raising.data, (raising.row+1, raising.col)),
                                shape=(len(diagonal), len(diagonal)))
    inter = raising + raising.T
    common = sparse.diags(diagonal + (coupling @ displacement)/2 + gain/2)
    eye = sparse.eye(len(diagonal))
    swap = -gain/2 * eye
    hamiltonian = sparse.bmat([[common-inter, swap],
                               [swap, common+inter+bias*eye]], format="csr")
    # Annihilating a photon in a linear field coupling can never leave this
    # finite space. The creation term on its top shell accounts for the full tail.
    def leakage(v):
        top = v[starts[-2]:]
        down = up[-1].T @ top
        return (coupling @ coupling)*(top @ top) + down @ down

    # A sharp charge at 10 with its original field vacuum is coherent at
    # +z/2 in this frame, including the amplitudes outside the trial space.
    initial = [np.array([exp(-(displacement @ displacement)/8)])]
    for n in range(degree):
        create = creation(shells[n], shells[n+1], displacement/2)
        initial.append((create @ initial[-1])/(n+1))
    return hamiltonian, leakage, np.concatenate(initial)


def spectrum(frequencies, displacement, bias, gain=1., degree=3):
    h, leakage, initial = projected(frequencies, displacement, bias, gain, degree)
    seed = np.random.default_rng(1013).normal(size=h.shape[0])
    energies, vectors = eigsh(h, k=2, which="SA", v0=seed, tol=1e-12)
    floor = min(0., bias) + min(frequencies)
    rows = []
    for energy, vector in zip(energies, vectors.T):
        a, b = np.split(vector, 2)
        defect = h @ vector - energy*vector
        residual = sqrt(defect @ defect + leakage(a) + leakage(b))
        rows.append(dict(energy=float(energy), residual=residual, x=2*a@b, at_13=b@b,
                         input_weight=(a @ initial)**2))
    low, high = rows
    if not (low["energy"] + low["residual"] < high["energy"] - high["residual"]
            and high["energy"] + high["residual"] < floor):
        raise ValueError("The two lines are unresolved below the photon bound.")
    for i, row in enumerate(rows):
        # A disjoint residual interval contains an eigenvalue. The min-max
        # lower bound on the third line excludes any intruder below the floor.
        other = rows[1-i]
        gap = min(floor-row["energy"], abs(row["energy"]-other["energy"])-other["residual"])
        row["sine_error"] = row["residual"]/gap
    return rows, floor


def arrival(lines, records):
    """Bound the terminal charge probability at 13 from an unfiltered launch at 10."""
    low, high = lines
    dwell = records * H
    phase = abs(remainder(dwell*(high["energy"]-low["energy"]), 2*pi))
    angle_error = dwell*(low["residual"]+high["residual"])
    # Each projector probability changes by at most the sine of the line angle.
    missing, norm2, smaller = 1., 0., 1.
    for row in lines:
        err = row["sine_error"]
        w, p = row["input_weight"], row["at_13"]
        missing -= max(0., w-err)
        norm2 += max(0., w-err) * max(0., p-err)
        smaller = min(smaller, sqrt((w+err)*(p+err)))
    # At launch the two projected vectors sum to minus the projected remainder.
    # At opposite phase the parallelogram law bounds their difference from below.
    tail = sqrt(missing)
    difference = sqrt(max(0., 2*norm2-missing))
    lower = max(0., difference-tail-(pi-phase+angle_error)*smaller)
    upper = min(1., 2*tail+(phase+angle_error)*smaller)
    if lower > upper:
        raise ValueError("Inconsistent terminal charge bounds")
    return dict(records=records, relative_phase_over_pi=dwell*(high["energy"]-low["energy"])/pi,
                phase_error_rad=angle_error, omitted_weight_upper=missing,
                probability_at_13=[lower**2, upper**2])


def dimer(bench):
    a, b = map(bench.sites.index, (10, 13))
    z, = [v for i, j, v in bench.links if (i, j) == (a, b)]
    potential = bench.energies(11)
    bias = potential[b] - potential[a]
    nu = bench.frequencies
    panels = {}
    for name, frequencies in (("principal", nu), ("turn_plus_one", nu+2*pi/H)):
        lines, floor = spectrum(frequencies, z, bias, degree=4)
        panels[name] = dict(lines=lines, third_line_lower=floor,
                            arrivals=[arrival(lines, n) for n in (768, 797)])
    shots = 64
    radius = sqrt(log(400)/(2*shots))  # 1% jointly over two fresh terminal banks
    for j, (larger, smaller) in enumerate((("principal", "turn_plus_one"), ("turn_plus_one", "principal"))):
        left = panels[larger]["arrivals"][j]["probability_at_13"][0]
        right = panels[smaller]["arrivals"][j]["probability_at_13"][1]
        if left-right <= 2*radius:
            raise ValueError("The charged arrivals do not separate the two frequency choices")
    return dict(bias=bias, heralds_per_duration=shots, joint_99_radius=radius, **panels)
