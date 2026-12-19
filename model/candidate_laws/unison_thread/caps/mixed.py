"""Conditional two-pulse clock sensitivity on the eight held settings, no outcomes."""

import json
from dataclasses import dataclass

import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
from scipy.special import rel_entr

from ...chime import ports, sphere
from ...unison_loom.connection import Mesh
from ...unison_spindle.law import RATIO, STEP, G
from ...unison_weave.law import PLUS, setup
from ..law import trigger
from ..passage.phase_check import _contacts
from . import prepare, read, remote

W = np.pi / 6
N = np.outer(ports.N[1], ports.N[1])
T = np.eye(3) - N
LABELS = ((2, 2), (20, 1))


@dataclass
class Pulse:
    label: int
    slot: int
    edge: int
    port: int
    angle: float

    def signed_grid(self, n=5):
        """Represent the grid angles with their original local sign."""
        return np.sign(self.angle) * (0.05 + np.arange(n) * 2 * np.pi / n)


def product(matrices, n=5):
    u = np.eye(n, dtype=complex)
    for mat in matrices:
        u = mat @ u
    return u


def inputs(seed, arm="pp"):
    key = f"{seed}-{arm}"
    metadata = json.loads((read.ROOT / "manifest.json").read_bytes())
    head, tape, _ = read.verify(read.ROOT / key, metadata["cases"][key])
    return head, {k: tape[k][:21] for k in ("lo", "hi", "lab")}


def setup_path(head, tape):
    """Read the stationary 3 path and the final swap, as in remote.polynomial."""
    mesh = Mesh(head)
    axes = setup(head)[-1]
    lookup = {tuple(k): i for i, k in enumerate(mesh.ends)}
    theta = (tape["lo"] - tape["hi"]) / np.sqrt(12)
    code = sphere._codes(head).reshape(80, -1, 3).transpose(1, 0, 2).astype(int)
    lo, hi = mesh.ends.T
    z = np.expm1(1j * theta[0, :, None, None])
    u = np.eye(5) + z * ports.P[axes] + z.conj() * ports.Q[axes]
    e = np.zeros_like(u)
    order = []
    where = {}
    turns = {}
    for t, lab in enumerate(tape["lab"]):
        turns[t + 1] = len(order)
        order.append(STEP)
        home = 3
        k = 0
        while k < 3:
            other = int(lab[home, k])
            edge = lookup[min(home, other), max(home, other)]
            signed = float(theta[t, edge]) * (1 if home < other else -1)
            item = Pulse(t + 1, k, edge, int(axes[edge]), signed)
            if home == 3:
                where[t + 1, k] = (len(order), item)
            order.append(ports.pulse(item.port, item.angle))
            if t == 20 and home == 3 and other == 0:
                order.append(u[edge].conj().T)
                home = 0
                k = int(np.flatnonzero(lab[home] == 3)[0])
            k += 1
        if t < 20:
            left = code[t, lo, (lab[lo] == hi[:, None]).argmax(1)]
            u, e = mesh.step(u, e, left // 3 % 3 - left // 27)
    pred = float(abs(PLUS.conj() @ product(order) @ PLUS) ** 2)
    np.testing.assert_allclose(
        pred, remote.polynomial(head, tape)[-1], atol=1e-10, rtol=0
    )
    return order, where, turns


def components(start, end, middle, px, py):
    """Coefficients of 1, exp(ix), exp(iy), exp(i(x+y)) or its doublet conjugates."""
    eye = np.eye(len(px))
    return np.array(
        [end @ y @ middle @ x @ start for y in (eye - py, py) for x in (eye - px, px)]
    )


def free(rate):
    out = np.zeros((5, 5), complex)
    out[:3, :3] = N + T * np.exp(-1j * W * rate)
    out[3:, 3:] = np.eye(2) * np.exp(-1j * W * RATIO * rate)
    return out


def rates(path, rate):
    order, where, turns = path
    changed = order.copy()
    for t in range(2, 22):
        changed[turns[t]] = free(rate)
    return changed, where, turns


def pair(path, x, y, single=False):
    order, where, turns = path
    i, a = where[x]
    j, b = where[y]
    start = product(order[:i]) @ PLUS
    end = PLUS.conj() @ product(order[j + 1 :])

    def triplet(m):
        return components(
            start[:3], end[:3], m, ports.P[a.port, :3, :3], ports.P[b.port, :3, :3]
        )

    block = product(order[i + 1 : j])
    doublet = components(
        start[3:],
        end[3:],
        block[3:, 3:],
        ports.Q[a.port, 3:, 3:],
        ports.Q[b.port, 3:, 3:],
    )
    if not single:
        return triplet(block[:3, :3]), doublet
    if b.label != a.label + 1:
        raise ValueError("expected neighbouring writes")
    k = turns[b.label]
    after = product(order[k + 1 : j])[:3, :3]
    before = product(order[i + 1 : k])[:3, :3]
    a0 = triplet(after @ N @ before)
    a1 = triplet(after @ T @ before)
    minus = a1[1] * a0[2].conj()
    plus = a0[1] * a1[2].conj()
    offset = (
        a0[1] * a0[2].conj() + a1[1] * a1[2].conj() + doublet[2] * doublet[1].conj()
    )
    return offset, minus, plus


def mixed(a, b):
    return a[1] * a[2].conj() + b[2] * b[1].conj()


def response(a, b, x, y):
    X, Y = np.meshgrid(x, y, indexing="ij")
    modes = np.stack(
        [np.ones_like(X), np.exp(1j * X), np.exp(1j * Y), np.exp(1j * (X + Y))]
    )
    return np.tensordot(a, modes, 1), np.tensordot(b, modes.conj(), 1)


def search():
    single = []
    distant = []
    for seed in prepare.HELD:
        path = setup_path(*inputs(seed))
        normal, stopped, slower = [rates(path, r) for r in (1, 0, 0.8)]
        for i in range(3):
            for j in range(3):
                for t in range(2, 20):
                    x, y = (t, i), (t + 1, j)
                    a, b = path[1][x][1], path[1][y][1]
                    left = i == 2 and a.port == 1
                    right = j == 0 and b.port == 1
                    if left or right:
                        offsets, minus, plus = pair(path, x, y, True)
                        if abs(plus if left else minus) > 1e-12:
                            raise ArithmeticError("aligned pulse")
                        single.append(
                            (
                                abs(minus if left else plus),
                                seed,
                                x,
                                y,
                                offsets,
                                minus,
                                plus,
                            )
                        )
                x, y = (2, i), (20, j)
                sets = tuple(pair(c, x, y) for c in (normal, stopped, slower))
                f, g, h = [mixed(*p) for p in sets]
                d = abs(f - g), abs(f - h)
                distant.append((min(d), seed, x, y, d, sets))
    return single, distant


def weights(x, y):
    """Interpolate the coefficient of exp(+i(x−y)). Return W for sum(W*P)."""

    def row(z, frequency):
        z = np.asarray(z, dtype=float)
        if z.shape != (5,) or not np.isfinite(z).all():
            raise ValueError("expected five finite signed angles")
        matrix = np.exp(1j * np.outer(z, np.arange(-2, 3)))
        if np.linalg.cond(matrix) > 1e6:
            raise ValueError("ill-conditioned angle grid")
        return np.linalg.solve(matrix.T, np.eye(5)[frequency + 2])

    return np.outer(row(x, 1), row(y, -1))


def profile(p, rival):
    """Design estimate of mean Bernoulli KL at the most favourable common phase."""
    a, b = rival

    def objective(phase):
        q = abs(a + np.exp(1j * np.asarray(phase)[..., None, None]) * b) ** 2
        return (rel_entr(p, q) + rel_entr(1 - p, 1 - q)).mean(axis=(-2, -1))

    grid = np.arange(120) * np.pi / 60
    vals = objective(grid)
    return min(
        minimize_scalar(
            objective, bounds=(g - np.pi / 60, g + np.pi / 60), method="bounded"
        ).fun
        for i, g in enumerate(grid)
        if vals[i] <= min(vals[i - 1], vals[(i + 1) % 120])
    )


def rank(distant, n):
    rows = []
    by_seed = {seed: setup_path(*inputs(seed))[1] for seed in prepare.HELD}
    for _, seed, x, y, _, sets in distant:
        angles = [by_seed[seed][k][1].signed_grid(n) for k in (x, y)]
        native, stop, slow = [response(*z, *angles) for z in sets]
        p = abs(sum(native)) ** 2
        scores = profile(p, stop), profile(p, slow)
        rows.append((min(scores), seed, x, y, scores))
    return sorted(rows, reverse=True)


def direct(head, tape, targets, x, y, one):
    """Algebra check at chosen angles via every simultaneously ready pair.

    These are conditional probabilities for the recorded route. No reordering,
    new contact outcomes, simulated signs, or additional settlements.
    """
    mesh = Mesh(head)
    ax = setup(head)[-1]
    code = sphere._codes(head).reshape(80, -1, 3).transpose(1, 0, 2).astype(int)
    theta = (tape["lo"] - tape["hi"]) / np.sqrt(12)
    for label, slot, angle in ((*targets[0], x), (*targets[1], y)):
        other = tape["lab"][label - 1, 3, slot]
        (edge,) = np.flatnonzero((mesh.ends == sorted([other, 3])).all(1))
        if theta[label - 1, edge] * angle >= 0 or other >= 3:
            raise ValueError("winner changed")
        theta[label - 1, edge] = -angle
    rates = np.array([1.0, 0.0, 0.8])
    hands = np.tile(PLUS[None, None, :, None], (len(rates), 80, 1, 1))
    turns = np.stack([expm(-1j * W * r * G) for r in rates])[:, None]
    for t, lab in enumerate(tape["lab"]):
        z = np.expm1(1j * theta[t, :, None, None])
        pulse = np.eye(5) + z * ports.P[ax] + z.conj() * ports.Q[ax]
        if t == 0:
            u = pulse.copy()
            electric = np.zeros_like(u)
        selected = t + 1 == targets[1][0] if one else t > 0
        hands = (turns if selected else STEP) @ hands
        gains, _ = _contacts(mesh.ends, lab, code[t], pulse, u[None], hands)
        if t < 20:
            hands[:, trigger(code[t]), :, 0] = PLUS
            u, electric = mesh.step(u, electric, gains)
    return (hands[:, 0, 0, 0] / np.sqrt(2), hands[:, 0, 3, 0] / np.sqrt(2))


def check(seed, targets, one):
    """Cross-check on a fixed irregular test grid, independent of experimental draws."""
    head, tape = inputs(seed)
    path = setup_path(head, tape)
    x, y = [path[1][k][1].signed_grid() for k in targets]
    jitter = np.array([-0.013, 0.015, 0, 0.018, -0.005])
    x = x + jitter
    y = y + jitter[::-1]
    w = weights(x, y)
    values = np.array([[direct(head, tape, targets, t, u, one) for u in y] for t in x])
    if one:
        k, minus, plus = pair(path, *targets, True)
    error = 0.0
    for i, r in enumerate((1.0, 0.0, 0.8)):
        if one:
            z = np.exp(-1j * W * r)
            forecast = k + minus * z + plus * z.conj()
        else:
            forecast = mixed(*pair(rates(path, r), *targets))
        for phi in (0.0, 0.581, 2.73):
            prob = abs(values[:, :, 0, i] + values[:, :, 1, i] * np.exp(1j * phi)) ** 2
            error = max(error, float(abs((w * prob).sum() - forecast)))
    if error > 1e-10:
        raise ArithmeticError("inconsistent angular coefficient")
    return error


def check_locked():
    """Compare all 150 values from the separately computed grid forecast."""
    locked = json.loads((prepare.HERE / "grid.json").read_bytes())
    x, y = np.asarray(locked["magnitudes"])
    w = weights(x, -y)
    errors = []
    for arm in ("pp", "pm"):
        path = setup_path(*inputs(1581001, arm))
        c, z = remote.model(locked["groups"][arm])
        for r in (1.0, 0.0, 0.8):
            a, b = pair(rates(path, r), *LABELS)
            p = abs(sum(response(a, b, x, -y))) ** 2
            q = abs(remote.amplitude(c, z, r).reshape(5, 5)) ** 2
            errors.append(
                [float(np.max(abs(p - q))), float(abs((w * q).sum() - mixed(a, b)))]
            )
    if np.max(errors) > 1e-10:
        raise ArithmeticError("different locked probabilities")
    return np.max(errors, axis=0).tolist()


def report():
    candidates, distant = search()
    best = max(candidates, key=lambda z: z[0])
    blank = next(z for z in candidates if z[1:4] == (1581001, (5, 2), (6, 0)))
    if max(abs(k) for k in blank[-2:]) > 1e-12:
        raise ArithmeticError("aligned null changed")
    _, seed, x, y, gaps, sets = max(distant, key=lambda z: z[0])
    if (seed, x, y) != (1581001, *LABELS):
        raise ArithmeticError("different planned pair")
    scores = {}
    for n in (4, 5):
        rows = rank(distant, n)
        chosen = next(z for z in rows if z[1:4] == (seed, x, y))
        scores[n] = dict(best=rows[0][1:], planned=chosen[-1])

    def parts(v):
        return [float(v.real), float(v.imag)]

    return dict(
        single_candidates=len(candidates),
        distant_candidates=len(distant),
        one=dict(
            seed=best[1],
            slots=best[2:4],
            offset=parts(best[4]),
            minus=parts(best[5]),
            plus=parts(best[6]),
            strength=best[0],
        ),
        null=dict(seed=blank[1], slots=blank[2:4], strength=blank[0]),
        distant=dict(
            seed=seed,
            slots=(x, y),
            native_stop_slow=[parts(mixed(*z)) for z in sets],
            gaps=gaps,
        ),
        profile_KL=scores,
        locked_errors=check_locked(),
        grid_check_errors=[check(z[1], z[2:4], True) for z in (best, blank)]
        + [check(seed, (x, y), False)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
