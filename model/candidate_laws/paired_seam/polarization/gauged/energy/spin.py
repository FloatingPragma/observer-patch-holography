"""Check the transfer on both spin slots, uniformly in the launch and its reference."""

from math import isfinite, sqrt

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh

from .....reciprocal_seam_v6.geometry import load_sphere
from ....reader import Band
from ...law import Law, hopping
from ..contact import panel
from ..lapse.path import HOMES
from ..timing.reader import ratio
from .calibration import EXTENDED, SHIFTS, comparison
from .law import Repair
from .multiplet import detectors, reduced, spin_launches
from .path import compare
from .reader import Record
from .spectrum import together_lower
from .spheres import axes, observe
from .witness import predict


# Fixed after a search in the compression. These are comparison designs.
EARLY = 131691.34
WINDOW = Band(EARLY-.01, EARLY+.01)
LATE = 13180000.
THIRD = 877090000.
TICKS = (.011, .012, .0125)
ERROR = 1e-12


def clock(t, ticks=TICKS, radius=ERROR):
    """No other occupations. Gauss fixes zero flux. No face on the path."""
    b = Law().matter(t, "weak", [2, 2, 2])
    hops, pairs = axes(csr_matrix(t), (0, 1, 2))
    bound = float(abs(b).sum(axis=1).max())
    rows = observe(b, (0, 1, 2), pairs, bound, ticks)
    reports = {HOMES[x]: Record(r.tilt, {HOMES[y]: v for y, v in r.split.items()}, r.home)
               for x, r in rows.items()}
    result = compare(hops, reports, 2*radius)
    rate = ratio(result["responses"][HOMES[2]].tilt, result["mixing_from_far_edge"])
    return {"reports": reports, "inferred": result, "receiver_tick": rate,
            "tick_settings": ticks, "radius": radius}


def bottom(h, seed=4332):
    """Construct a trial space. No use of eigenvalue ordering in the bounds."""
    start = np.random.default_rng(seed).normal(size=h.shape[0])
    _, directions = eigsh(h, k=32, which="SA", v0=start, tol=1e-12, ncv=110)
    basis = np.linalg.qr(directions)[0]
    energy, axes = np.linalg.eigh(basis.conj().T @ (h @ basis))
    return energy[:24], basis @ axes[:, :24]


def least(a):
    return float(np.linalg.svd(a, compute_uv=False)[-1])


def audit(h, energy, basis):
    """Round the trial basis to an isometry and enclose its residual."""
    norm = float(abs(h).sum(axis=1).max())
    defect = float(np.linalg.norm(basis.conj().T @ basis-np.eye(len(energy))))+5e-14
    if not (defect < .01 and max(abs(energy)) <= norm):
        raise ValueError("Unresolved compression")
    polar = defect/(1+sqrt(1-defect))
    residual = float(np.linalg.norm(h @ basis-basis*energy))+1e-11+2*norm*polar
    return polar, residual


def appointment(h, energy, basis, tick, centre):
    """The far observer tests the same parity sector and keeps the full spin space."""
    if tick.low <= 0 or not isfinite(centre) or centre < tick.high/2:
        raise ValueError("Need a forward local clock")
    n = round(2*centre/sum(tick))
    out, matrix = at_duration(h, energy, basis, tick.scale(n))
    return dict(out, receiver_ticks=n), matrix


def at_duration(h, energy, basis, duration):
    """Include both local clock intervals when comparing different spin cuts."""
    if duration.low < 0:
        raise ValueError("A forward comparison needs nonnegative duration")
    t = sum(duration)/2
    dt = (duration.high-duration.low)/2
    polar, residual = audit(h, energy, basis)
    launch = basis.conj().T @ spin_launches(0)
    receive = spin_launches(2).conj().T @ basis
    before, after = least(launch)-polar, least(receive)-polar
    if not (0 < before <= 1 and 0 < after <= 1):
        raise ValueError("No control on the complete spin space")
    joint = least(basis[np.hstack(detectors(2))])-polar
    invariance = duration.high*residual
    projected = together_lower(max(0., before-invariance), max(0., joint))
    # Bound the unmodelled part at both ends. Remove a common phase
    # before varying the event time over its inferred window.
    spread = float(np.ptp(energy))/2
    error = (sqrt((1-before**2)*(1-after**2))+2*invariance+spread*dt
             + (2+polar)*polar+1e-8)
    centred = energy-(max(energy)+min(energy))/2
    matrix = receive @ (np.exp(-1j*centred*t)[:, None]*launch)
    minimum = least(matrix)
    out = {"duration": duration, "residual": residual,
           "joint_throughout": projected, "launch_weight": before**2,
           "error": error, "least_amplitude": minimum,
           "spin_up_upper": min(1., abs(matrix[0, 0])+error)**2,
           "success_lower": max(0., minimum-error)**2}
    if minimum > error:
        out["conditional_fidelity"] = 1-(error/minimum)**2
    return out, matrix


def recovery(matrix):
    """Success operator. The other outcome has effect I minus K* K."""
    return least(matrix)*np.linalg.inv(matrix)


def transport(repair=Repair(), seed=4332, *, magnitude=2):
    t = panel(hopping(load_sphere(1)), HOMES, 2)
    h = reduced(t, repair, magnitude)
    e, v = bottom(h, seed)
    pilot = comparison(t, TICKS[-1], shifts=EXTENDED if magnitude == 3 else SHIFTS)
    tick = pilot["tick_envelope"]
    early, _ = appointment(h, e, v, tick, LATE if magnitude == 3 else EARLY)
    late, matrix = appointment(h, e, v, tick, THIRD if magnitude == 3 else LATE)
    answer = {"homes": HOMES, "counter": magnitude, "long_clock": pilot,
              "rule": repair, "early": early, "late": late}
    if magnitude == 2:
        answer["short_clock"] = clock(t)
        answer["shared_window"] = at_duration(h, e, v, WINDOW)[0]
    if late["success_lower"]:
        answer["two_bases"] = predict(late["success_lower"], late["conditional_fidelity"])
        k = recovery(matrix)
        answer.update(filter_real=k.real.tolist(), filter_imag=k.imag.tolist())
    return answer
