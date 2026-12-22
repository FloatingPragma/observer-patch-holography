"""Independent pulse and port readers in the initial holder's basis."""

import numpy as np
from numpy.linalg import norm
from ..chime import ports
from .carrier import SETTINGS, SCALE, need

# Worst-case quantization radii for a read, ray, transport and contrast.
T = ports.M[SETTINGS]
I = np.linalg.inv(T[:3])
R = 0.50001 / SCALE
E = R * np.sqrt(1 + 27 * norm(I, 2) ** 2)
F = 6 * R * norm(I, 2) ** 2
J = np.array([1.0, -1.0, -1.0, -1.0])


def photon(vals):
    energy = vals[0]
    v = I @ (2 * vals[1:4] - energy)
    need(abs(norm(v) - energy) <= np.sqrt(2) * E, "single ray")
    need(
        abs(2 * vals[4] - energy - T[3] @ v) < 2 * R + np.sqrt(2) * E, "extra polarizer"
    )
    return np.r_[energy, v]


def rotation(array):
    data = 2 * array.reshape(4, 4) - 1
    test = I @ data[:3, :3].T @ I.T
    need(np.max(abs(T @ test @ T.T - data.T)) <= F + 2 * R, "extra pilot")
    need(
        np.max(abs(np.linalg.svd(test, compute_uv=False) - 1)) <= F
        and np.linalg.det(test) > 0,
        "pilot",
    )
    return test


A = 2 * np.sqrt(3) * R * norm(I, 2)


def contrast(pilot):
    a = I @ (2 * pilot[:3] - 1)
    need(abs(T[3] @ a - (2 * pilot[3] - 1)) <= A + 2 * R, "fourth reading")
    return a


def readaxis(entry, n):
    o = rotation(entry[12:28] / SCALE)
    near = contrast(entry[28:32] / SCALE)
    far = contrast(entry[32:36] / SCALE)
    need(norm(near + o.T @ far) <= 2 * A + F * norm(far), "complement")
    need(norm(2 * near - n + o.T @ n) <= 2 * A + F, "port")
    return near


def ph(entry):
    a, b, c, d = entry[36:] / SCALE
    return complex(a, b), complex(c, d)


def pull(v, frame, n, err):
    # frame is the estimated pull back to launch. Each of its n factors
    # differs from an orthogonal matrix by at most F in operator norm.
    return np.r_[v[0], frame @ v[1:]], err + ((1 + F) ** n - 1) * norm(v[1:])


def solve(rows):
    a, b, u, v = (np.asarray(k) for k in zip(*rows))
    x, _, _, sv = np.linalg.lstsq(a, b, rcond=1e-14)
    lower = sv[-1] - norm(u)
    if lower <= 0:
        return None
    r = (norm(a @ x - b) + norm(v) + norm(u) * norm(x)) / lower
    if r > 0.02:
        return None
    return x, r


def interval(x, r):
    m = x @ (J * x)
    w = r * (2 * norm(x) + r)
    return [float(m - w), float(m + w)]


def forecast(state, axis):
    if state is None:
        return 0.5, 1.0
    x, r = state
    if x[0] <= 0 or x[0] < norm(x[1:]):
        return 0.5, 1.0
    return (1 + axis @ x[1:] / x[0]) / 2, min(1.0, r / x[0])


def advance(state, item, *, omit=False):
    x, r = state
    out = x.copy()
    if not omit:
        out += photon(item[:5]) - photon(item[5:10])
        r += 2 * E
    r += F * norm(out[1:])
    out[1:] = rotation(item[10:]) @ out[1:]
    return out, r


def decode(offers):
    rows = []
    s = np.zeros(4)
    err = 0
    count = 0
    frame = np.eye(3)
    for k, (axis, reading, moved, raw) in enumerate(offers[:16], 1):
        a = np.r_[2 * reading - 1, -frame @ axis]
        u = 2 * R + (1 + F) ** count * (1 + A) - 1
        rows.append((a, -a @ s, u, u * (norm(s) + err) + norm(a) * err))
        if k >= 4:
            state = solve(rows)
            if state is not None:
                return k, state
        if moved:
            v, r = pull(photon(raw[:5]) - photon(raw[5:10]), frame, count, 2 * E)
            s += v
            err += r
            frame = frame @ rotation(raw[10:]).T
            count += 1
    return 0, None


def classify(bounds):
    """Audit the opening hypothesis only after solving for a continuous value."""
    low, high = bounds
    labels = {
        "parallel": 0.0,
        "acute": 2 - 2 / np.sqrt(5),
        "obtuse": 2 + 2 / np.sqrt(5),
        "opposite": 4.0,
    }
    matches = [name for name, value in labels.items() if low <= value <= high]
    if not matches:
        return "outside"
    return matches[0] if len(matches) == 1 else "ambiguous"


def check_apertures(offers, final, fit, stats):
    k, state = decode(offers)
    if state is None:
        return
    stats["port"] += 1
    x, r = state
    stats["port_" + classify(interval(x, r))] += 1
    if fit is not None:
        stats["both"] += 1
        need(norm(x - fit["h"]) <= r + fit["radius"], "scale disagreement")
        low, high = interval(x, r)
        need(low <= fit["invariant"][1] and high >= fit["invariant"][0], "gap")
    for step, (axis, q, moved, pulse) in enumerate(offers, 1):
        if step > k:
            probability, err = forecast(state, axis)
            need(abs(q - probability) <= err + A + R, "later power")
            stats["port_forecast"] += 1
        if moved:
            state = advance(state, pulse)
    if final is not None:
        total = photon(final[:5]) + photon(final[5:10])
        need(norm(total - state[0]) <= 2 * E + state[1], "release from ratios")
        stats["port_end"] += 1


class Reader:
    """Freeze the first resolved impulse estimate, keeping each later probe out."""

    def __init__(self):
        self.items = []
        self.latest = None
        self.spare = None
        self.fit = None
        self.steps = []
        self.frame = np.eye(3)
        self.position = np.zeros(4)
        self.error = 0.0

    def cross(self, item):
        if self.latest is not None:
            self.spare = advance(self.latest, item, omit=True)
            self.latest = advance(self.latest, item)
            return
        if len(self.items) >= 8:
            return
        v = photon(item[:5]) - photon(item[5:10])
        d, r = pull(v, self.frame, len(self.items), 2 * E)
        s, h = self.position, self.error
        row = 2 * J * d
        target = -(s + d / 2) @ row
        bound = 2 * (h * norm(d) + r * (norm(s) + norm(d))) + 2 * h * r + r * r
        self.steps.append((row, target, 2 * r, bound))
        self.position = s + d
        self.error += r
        self.frame = self.frame @ rotation(item[10:]).T
        self.items.append(item)
        if len(self.items) < 4:
            return
        state = solve(self.steps)
        if state is not None:
            x, r = state
            self.fit = dict(h=x, radius=r, invariant=interval(x, r))
            self.latest = state
            for sample in self.items:
                self.latest = advance(self.latest, sample)

    def verify_release(self, item):
        actual = photon(item[:5]) + photon(item[5:10])
        if self.latest is not None:
            x, r = self.latest
            need(norm(actual - x) <= 2 * E + r, "release from pulses")
