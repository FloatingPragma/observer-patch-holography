"""Bounds for a travelling clock from counts. Only the analysis ports need calibration."""

import json

import numpy as np
from scipy.linalg import expm

from . import date, moving as m, pair

# Orthonormal Hermitian basis in the Frobenius inner product.
PAULI = np.array([[[1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1j], [1j, 0]],
                  [[1, 0], [0, -1]]])/np.sqrt(2)
TENSOR = np.array([np.kron(a, b) for a in PAULI for b in PAULI])


def resolution(n):
    return np.sqrt(20/n)+1.1e-8


def check_counts(counts):
    if np.any((counts < 0) | (counts > m.TRIALS)):
        raise ValueError("Invalid hit count.")
    return counts/m.TRIALS


def model(cal, n, order):
    """Use only the clocks and the charge changes. Remove one common price."""
    g, u = float(cal.g.mid()), float(cal.step.mid())*1.5
    prices = np.where(np.arange(n) % 2, u, -u)
    swap = g*np.array([[1., -1.], [-1., 1.]])
    free = expm(-1j*swap)
    pulse = expm(-1j*(swap+np.diag([-u, u])))
    # Construct the matchings independently in the reported order.
    sets = []
    for j in order:
        level = max((i+1 for i, layer in enumerate(sets) if any(abs(j-k) <= 1 for k in layer)),
                    default=0)
        if level == len(sets):
            sets.append([])
        sets[level].append(j)
    charged, neutral, turns = [], [], []
    for active in sets:
        x = np.diag(np.exp(-1j*prices))
        y = np.eye(n, dtype=complex)
        for j in active:
            x[j:j+2, j:j+2] = pulse if j % 2 == 0 else pulse[::-1, ::-1]
            y[j:j+2, j:j+2] = free
        turns.append(pair.joint(x, y, active))
        charged.append(x)
        neutral.append(y)
    return pair.Release(turns, charged, neutral, pulse, np.exp(-2j*u))


def uncertainty(cal):
    # Per matched comparison at most two nontrivial exchanges. Bound pulse
    # and delay errors on one arm with at most three pulses and 113 waits.
    g, u = float(cal.g.rad()), 1.5*float(cal.step.rad())
    return 2*g+u+1e-10, 3*g+116*u+1e-10


def coordinates(states):
    return np.einsum("ai,kij,aj->ak", states.conj(), PAULI, states).real


def left_inverse(frame):
    inverse = np.linalg.inv(frame)
    defect = np.linalg.norm(inverse @ frame-np.eye(len(frame)))
    if not defect < 1e-10 or not np.linalg.norm(inverse, 2) < 6:
        raise ValueError("Unresolved instrument frame.")
    return inverse


def ports(table, exp, site, pulse_error):
    """Tomography of a selected port including the probability of getting there."""
    p = check_counts(np.asarray(table))
    # A Choi matrix in input, output order pairs with rho^T times E.
    x = coordinates(exp.inputs().conj())
    y = coordinates(exp.analysers(site).conj())
    design = np.einsum("ia,jb->ijab", x, y).reshape(6, 6, 16)
    inverse = left_inverse(design[:4, :4].reshape(16, 16))
    coeff = inverse @ p[:4, :4].ravel()
    width = resolution(m.TRIALS)+2*pulse_error
    bound = 4*width*np.linalg.norm(inverse, 2)+1e-10
    if np.max(abs(design @ coeff-p)) > bound+width:
        raise ValueError("Held clock output contradicts the reconstruction.")
    choi = np.einsum("i,ijk->jk", coeff, TENSOR)
    if np.linalg.eigvalsh(choi)[0] < -bound:
        raise ValueError("Nonpositive clock response.")
    transposed = choi.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    return np.linalg.eigvalsh(transposed)[0], bound


def arrival(row, exp, pulse_error):
    bank = np.asarray(row["bonds"])
    if bank.shape != (4, exp.n) or np.any(bank.sum(axis=1) != m.TRIALS):
        raise ValueError("Incomplete bond outcomes.")
    p = check_counts(bank)[:, :-1]
    frame = coordinates(exp.inputs())
    inverse = left_inverse(frame[:4])
    coeff = inverse @ p
    near = exp.n//2
    far = coeff[:, near:]
    radius = resolution(m.TRIALS)+pulse_error
    err = 2*np.linalg.norm(inverse, 2)*radius+1e-10
    held = check_counts(np.asarray(row["held"]))
    if np.max(abs(frame[4:] @ far.sum(axis=1)-held[:2])) > err+radius:
        raise ValueError("Held settings disagree.")
    effects = np.einsum("ij,ikl->jkl", far, PAULI)
    high = np.linalg.eigvalsh(effects.sum(axis=0))
    local = np.linalg.eigvalsh(effects)[:, 0]
    return dict(pooled=high, by_bond=local.sum(), assisted=local, error=err,
                sharp=p[0, near:].sum(), chance=held[2])


def decode(arm, site, stop, order):
    cal = date.Calibration.open(arm["opening"])
    exp = model(cal, len(order)+1, order)
    time_error, pulse_error = uncertainty(cal)
    key = [cal.decode(r["clock"]) for r in arm["masked"]]
    if any(k != l*len(exp.turns) for l, k, _, _ in key):
        raise ValueError("Timed order disagrees with the clocks.")
    dates = [d[0] for d in key]
    if sorted(dates) != m.t.STOPS:
        raise ValueError("Missing or repeated stop.")
    result = {}
    basis = exp.inputs()
    for l, _, blocks, a, b in exp.evolve(dates):
        row = arm["masked"][dates.index(l)]
        bound = resolution(m.TRIALS)+pulse_error+time_error*l*len(exp.turns)
        predicted = np.sum(abs(blocks @ basis.T)**2, axis=1).T
        far = exp.n//2
        solo = sum((abs(a[1:]*b[:-1])**2+abs(a[:-1]*b[1:])**2)[far:])
        p = check_counts(np.asarray(row["bonds"]))
        if (np.max(abs(predicted[:4]-p[:, :-1])) > bound or
                np.max(abs(1-predicted[:4].sum(axis=1)-p[:, -1])) > bound or
                np.max(abs(predicted[4:, far:].sum(axis=1)-
                           check_counts(np.asarray(row["held"][:2])))) > bound or
                abs(solo-row["held"][2]/m.TRIALS) > bound):
            raise ValueError("Clock prediction missed a moving count.")
        result[l] = arrival(row, exp, pulse_error)
        if l == stop:
            for tag in ("open", "copied"):
                prediction = m.port(exp, site, blocks[site], tag == "copied")
                obs = np.array(arm["detector"][tag])
                if np.max(abs(prediction-check_counts(obs))) > bound+pulse_error:
                    raise ValueError("Clock prediction missed a port.")
                result[l][tag] = ports(obs, exp, site, pulse_error)
    if dates != arm["key"]:
        raise ValueError("Clock missed a date.")
    return result


if __name__ == "__main__":
    data = json.loads(m.OUTPUT.read_bytes())
    for name, sizes in m.source.SIZES.items():
        for n in sizes:
            label = name+str(n)
            site, stop = m.RECEIVER[label]
            result = decode(data["arms"][label], site, stop, m.source.entry(name, n)["order"])
            peak = result[stop]
            print(label, site, stop, peak["open"], peak["copied"],
                  peak["assisted"][site-n//2], peak["error"])
            for l in (stop, 128):
                r = result[l]
                print(l, r["pooled"], r["by_bond"], r["sharp"], r["chance"])
