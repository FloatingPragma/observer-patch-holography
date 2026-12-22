"""Port intensities and the two-wave register. The final law remains open."""

from mpmath import mp
import numpy as np
from ..chime import ports, sphere
from ..unison_loom.connection import S

SCALE = 2**21
SETTINGS = [0, 1, 5, 4]
RAYS = ports.Q[:, 3:, 3:]
ANALYSERS = RAYS[SETTINGS]
POLAR = np.linalg.eigh(RAYS)[1][:, :, -1]
WIDTH = 26


def need(ok, key):
    if not ok:
        raise ValueError(key)


def detector(v):
    return np.r_[np.vdot(v, v).real, ((v.conj() @ ANALYSERS) @ v).real]


def pilots(u):
    return np.array([detector(u @ p)[1:] for p in POLAR[SETTINGS]]).ravel()


def encode(*values):
    x = np.rint(np.concatenate(values) * SCALE)
    need(np.all((x >= 0) & (x < 2**31)), "meter overflow")
    return x.astype("<i4")


def prepare(seed, loads):
    ports_at = np.random.default_rng([seed, 7301]).integers(12, size=(len(loads), 2))
    waves = POLAR[ports_at].copy()
    waves[np.arange(2)[None, :] >= np.asarray(loads)[:, None]] = 0
    return waves


def lift(a):
    return np.array([mp.mpc(complex(x)) for x in a.ravel()], object).reshape(a.shape)


def reflect(x, y, w, check):
    a = x[0] * y[1] - x[1] * y[0]
    b = w[0] * y[1] - w[1] * y[0]
    d = (a * a.conjugate() + b * b.conjugate()).real
    if not d:
        return x, w
    if check:
        v = (a * w - b * x) * (2 / d)
        return x + v * b.conjugate(), w - v * a.conjugate()
    s = (a * a.conjugate() - b * b.conjugate()).real / d
    r = 2 * a * b.conjugate() / d
    return x * s + w * r, x * r.conjugate() - w * s


SIZE = WIDTH + 14


def response(x, u, p, reverse):
    sent = x @ u.T
    if reverse:
        channel = ports.Q[p, 3:, 3:]
        op = (channel + np.eye(2) - u.conj().T @ channel @ u) / 2
        e = np.vdot(x, x).real
        if e == 0:
            return 0.5
        return float(sum(np.vdot(row, op @ row).real for row in x) / e)
    return (1 + power(x, p) - power(sent, p)) / 2


def calibrate(u, p):
    return [response(POLAR[[z]], u, p, False) for z in SETTINGS]


def observed(v, tag):
    a, b = v
    w = a[0] * b[1] - a[1] * b[0]

    # Signed, balanced differences of four intensities against each reference.
    def compare(r):
        return [(abs(w + s * r) ** 2 - abs(w - s * r) ** 2) / 4 for s in (1, 1j)]

    difference = np.rint(SCALE * np.array(compare(tag) + compare(1)))
    need(np.all(abs(difference) < 2**31), "phase overflow")
    return difference.astype("<i4")


def power(v, setting):
    budget = np.vdot(v, v).real
    if budget == 0:
        return 0.5
    value = np.sum(abs(v @ POLAR[setting].conj()) ** 2)
    return float(np.clip(value / budget, 0, 1))


class Carrier:
    def __init__(self, info, writes, seed, reverse):
        self.n = len(info["faces"])
        self.port = writes.port
        self.idx = writes.idx
        self.power = sum(info["initial_loads"])
        self.count = np.array(info["initial_loads"], dtype=int)
        self.waves = lift(prepare(seed, self.count))
        self.tag = np.ones(self.n, complex)
        self.reverse = reverse
        self.events = []
        self.batches = sphere._layers(writes.order, info["partners"], reverse)

    def move(self, links, arm, lo, hi):
        """Compare real contacts and write both offers before the load service."""
        lab = np.zeros((self.n, 3, SIZE), dtype="<i4")
        q = self.waves
        m = self.count
        current = np.zeros(len(links))
        for ids, ii, jj, ls, rs in self.batches:
            k = self.idx[ids]
            a = m[ii]
            b = m[jj]
            delta = lo[k] - hi[k]
            left = (a + b) // 2 + (((a + b) % 2) * (delta > 0))
            for t in np.flatnonzero(a + b == 3):
                lower = a[t] == 2
                i, s = (ii[t], ls[t]) if lower else (jj[t], rs[t])
                u = links[k[t], 3:, 3:]
                if not lower:
                    u = u.conj().T
                port = self.port[k[t]]
                v = q[i].astype(complex)
                p = response(v, u, port, self.reverse)
                lab[i, s, 12:28] = encode(pilots(u))
                lab[i, s, 28:36] = encode(
                    np.array(calibrate(u, port)), np.array(calibrate(u.conj().T, port))
                )
                lab[i, s, 36:] = observed(v, self.tag[i])
                lab[i, s, 1] = 1 + round(p * SCALE)
                if arm == "balance":
                    contrast = 2 * (lab[i, s, 1] - 1) / SCALE - 1
                    shift = (contrast if lower else -contrast) / np.sqrt(S)
                    lo[k[t]] -= shift
                    hi[k[t]] += shift
                    left[t] = 1 + int(lo[k[t]] > hi[k[t]])
            right = a + b - left
            lab[ii, ls, 0] = 27 * a + 9 * b + 3 * left + right
            lab[jj, rs, 0] = 27 * b + 9 * a + 3 * right + left
            current[k] = left - a
            m[ii], m[jj] = left, right
            for z in np.flatnonzero(a != left):
                i, j, s = ii[z], jj[z], ls[z]
                u = links[k[z], 3:, 3:]
                if a[z] < left[z]:
                    i, j, s = j, i, rs[z]
                    u = u.conj().T
                before, beside = int(lab[i, s, 0]) // 27, int(lab[i, s, 0]) // 9 % 3
                unit = u
                u = lift(u)
                if (before, beside) == (1, 0):
                    q[j, 0] = u @ q[i, 0]
                    q[i, 0] = 0
                elif (before, beside) == (2, 0):
                    lab[i, s, 36:] = observed(q[i].astype(complex), self.tag[i])
                    lab[i, s, 2:12] = encode(
                        detector(q[i, 0].astype(complex)),
                        detector(q[i, 1].astype(complex)),
                    )
                    q[j, 0] = u @ q[i, 1]
                    q[i, 1] = 0
                else:
                    need((before, beside) == (2, 1), "contact")
                    x, y = q[i].copy()
                    w = u.conj().T @ q[j, 0]
                    t, o = reflect(x, y, w, self.reverse)
                    lab[i, s, 2:28] = encode(
                        detector(w.astype(complex)),
                        detector(o.astype(complex)),
                        pilots(unit),
                    )
                    q[i, 0] = o
                    q[i, 1] = 0
                    self.tag[j] = self.tag[i] * np.linalg.det(unit)
                    q[j, 0], q[j, 1] = u @ y, -(u @ t)
        need(
            abs(np.vdot(q.astype(complex), q.astype(complex)).real - self.power) < 1e-7
            and m.sum() == self.power,
            "total",
        )
        self.events.append(lab.reshape(self.n, -1))
        return current
