"""Launch and receive the two measured lines using only charged visits and waits."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.spatial import cKDTree

from . import source_push as push

m = push.m
WIDTH = 64
STOPS = (2, 3, 4, 8, 16, 32, 64)


def coordinates(v):
    """Euclidean separation equals pure-state trace distance."""
    p = v[0].conj()*v[1]
    return np.column_stack((p.real, p.imag, abs(v[0])**2))


def design(measured):
    """Meet two lists of three visits. Only crossing estimates enter."""
    t = abs(np.mean(measured["tilt"]))
    w = np.arccos(np.mean(measured["half_trace"]))/2
    z = t/np.hypot(1, t)
    c = np.cos(w)+1j*z*np.sin(w)
    s = 1j*np.sin(w)/np.hypot(1, t)
    a = np.array([[c, s], [s, c.conjugate()]])
    phases = np.exp(1j*w*z*np.arange(WIDTH))
    waits = np.stack((phases, phases.conj()))
    front = np.array([[1.], [0.]])
    back = np.sqrt(np.array([[1+z], [1-z]])/2)
    for _ in range(3):
        front = ((a @ front)[:, :, None]*waits[:, None, :]).reshape(2, -1)
        last = back[:, :, None]*waits[:, None, :].conj()
        back = a.conj().T @ last.reshape(2, -1)
    dist, ix = cKDTree(coordinates(front)).query(coordinates(back), distance_upper_bound=.0001)
    j = dist.argmin()
    if dist[j] >= 5e-6:
        raise ValueError("No resolved sequence")
    left = np.unravel_index(ix[j], (WIDTH,)*3)
    right = np.unravel_index(j, (WIDTH,)*3)
    return list(map(int, (*left, *right[::-1])))


def age(a, rho):
    """Three independent uniform waits. The reader retains every trial."""
    for _ in range(3):
        pieces = [rho]
        for _ in range(3):
            pieces.append(a @ pieces[-1] @ a.conj().T)
        rho = sum(pieces)/4
    return rho


def controller(a, wait, schedule):
    unit = np.eye(len(a))
    for count in schedule:
        unit = np.linalg.matrix_power(wait, count) @ a @ unit
    return unit


def trials(a, u, control, start, mark):
    v = np.eye(2)[start]
    rho = np.outer(v, v)
    if mark:
        # Pull the first position record back through the initial turn.
        rho = a.conj().T @ np.diag(np.diag(a @ rho @ a.conj().T)) @ a
    rho = age(a, control @ rho @ control.conj().T)
    held = []
    for n in (0, 1, 2, 64, 512):
        turn = np.linalg.matrix_power(a, n)
        held.append((turn @ rho @ turn.conj().T)[0, 0].real)
    # Reverse the actual visit order, keeping the sign of every price.
    received = []
    for n in STOPS:
        far = np.linalg.matrix_power(u, n)[-2:, :2]
        out = control.T @ far
        received.append(np.diag(out @ rho @ out.conj().T).real)
    return dict(inner=np.round(held, 11).tolist(), far=np.round(received, 11).tolist())


def compare(a, u, control):
    """Give two independent receivers a common delay, or independent delays."""
    far = np.linalg.matrix_power(u, STOPS[-1])[-2:, :2]
    inputs = list(np.eye(2))+[np.array([1., z])/np.sqrt(2) for z in (1, -1, 1j, -1j)]
    weights = np.array([1.])
    for _ in range(3):
        weights = np.convolve(weights, np.full(4, .25))
    result = []
    for mark in (False, True):
        # The marked control copies the sharp input address before preparation.
        banks = []
        for v in inputs:
            rho = np.outer(v, v.conj())
            if mark:
                rho = np.diag(np.diag(rho))
            cell = control @ rho @ control.conj().T
            out = []
            for _ in weights:
                out.append(far @ cell @ far.conj().T)
                cell = a @ cell @ a.conj().T
            banks.append(out)
        runs = np.array(banks)
        for shared in (True, False):
            if shared:
                w, r = weights, runs
            else:
                w, r = np.ones(1), np.einsum("j,ijab->iab", weights, runs)[:, None]
            scores = []
            for other in (r, r[np.arange(6) ^ 1]):
                joint = r.trace(axis1=2, axis2=3)*other.trace(axis1=2, axis2=3)
                trace = np.einsum("ijab,ijba->ij", r, other)
                scores.append(float(((joint-trace).real @ w).mean()/2))
            result.append(np.round(scores, 11).tolist())
    return result


def forecast(obs, schedule):
    """Use only the two crossing estimates. All finite boundaries are retained."""
    t = np.mean(obs["tilt"])
    w = np.arccos(np.mean(obs["half_trace"]))/2
    g = w/np.hypot(1, t)
    d = g*t
    diagonal = np.diag([-d, d])
    swap = g*np.array([[1., -1.], [-1., 1.]])
    cell = expm(-1j*(diagonal+swap))
    reader = controller(cell, expm(-1j*diagonal), schedule).T
    # Incoming stationary directions, without replaying the launch.
    _, lines = np.linalg.eigh(diagonal+swap)
    unit = np.eye(8)
    for parity in (0, 1):
        layer = np.kron(np.eye(4), diagonal)
        for j in range(parity, 7, 2):
            layer[j:j+2, j:j+2] += swap
        unit = expm(-1j*layer) @ unit
    far = np.linalg.matrix_power(unit, STOPS[-1])[-2:, :2]
    return np.round((abs(reader @ far @ lines)**2).T, 10).tolist()


def read(mounted=False):
    data = Path(push.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    receipt = json.loads(data)
    layers = m.visits(m.waves.wiring(mounted))
    assert layers == receipt["visits"] and receipt["path"] == list(m.PATH)
    panels = []
    for row in receipt["panels"]:
        obs = push.estimate(row["blank"], row["readings"])
        schedule = design(obs)
        f = row["field"]
        _, half = m.flight(f, -3-f, layers[:1])
        _, both = m.flight(f, -3-f, layers)
        a = half(0, 1)[1:3, 1:3]
        wait = half(0, 0)[1:3, 1:3]
        u = both(0, 1)[1:9, 1:9]
        start = int(obs["tilt"][1] < 0)
        control = controller(a, wait, schedule)
        reports = [trials(a, u, control, start ^ i, mark)
                   for mark in (False, True) for i in (0, 1)]
        # Equal pairs add only common phases except at unmatched endpoints
        # on the intercell layer. Strip the common phase on the interior.
        changed = u.copy()
        changed[[0, -1]] *= np.exp(-.2j)
        altered = [trials(a, changed, control, start ^ i, False)["far"][-1]
                   for i in (0, 1)]
        panels.append(dict(field=f, waits=schedule, lower_start=start, reports=reports,
                           comparison=compare(a, u, control), predicted=forecast(obs, schedule),
                           equal_price=altered))
    return dict(manifest_sha256=m.step.PIN, archive_sha256=m.step.DIGEST,
                charge_sha256=sha256(data).hexdigest(), sweeps=list(STOPS), panels=panels,
                electron_rest_energy=None)


if __name__ == "__main__":
    m.cli(read, __file__)
