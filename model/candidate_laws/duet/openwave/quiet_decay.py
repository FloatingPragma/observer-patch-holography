"""Uniform loss of launch information on the question and ready clocks at the floor."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from math import inf, nextafter, pi, sqrt
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from .. import candidate as law
from ..quantum.instrument import event, pair_branches
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
QUESTION = "0.999912"
TICK = "0.999922"
# The first endpoint is the listener for a marked load edge. D is traced out.
GAPS = {
    "TT_question": "0.00376",
    "TT_tick": "0.00296",
    "TD_question": "0.00376",
    "TD_tick": "0.00296",
    "DT_tick": "0.00376",
}


def check(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=1e-12)


def floor_checks(sim):
    """Check the proposal, floor, sector, filter and two-line overlap assumptions."""
    assert law.BETA == 1 / 16 and law.MINIMUM2 == 6
    check(law.GAMMA, (3 + sqrt(5)) / 2)
    assert sim.mesh.n == 20 and len(sim.mesh.pair) == 30
    for home in range(sim.mesh.n):
        incident = np.any(sim.mesh.pair == home, axis=1)
        assert sorted(sim.mesh.port[incident]) == [0, 1, 5]
        rate = touch(sim, {home})
        assert rate == Fraction(11, 80)
        assert Fraction(str(law.OFFER_WEIGHTS[0])) / 30 / rate == Fraction(26, 165)
        _, (ready, wait) = sim.readiness_amplitudes(sim.store_levels(home))
        store = 3 - np.array([0, 1, 1, law.GAMMA, law.GAMMA])
        check(ready, np.exp((-0.5 + 1j) * store / 16))
        check(wait, np.sqrt(1 - np.exp(-store / 16)))
    count = 0
    for kind, outcome, size in (
        ("load", "quiet", 30),
        ("reserve", "empty_reserve", 30),
        ("face", "stable", 12),
    ):
        for i in range(size):
            for choice in range(len(sim.face_homes[i]) if kind == "face" else 2):
                row = sim.apply(law.Opportunity(kind, i, choice))
                assert row["before"] == row["after"] and row["outcome"] == outcome
                count += 1
    lines = []
    for port in (0, 5):
        u = law.pulse(port, pi / 6)
        check(u[:3, 3:], 0)
        check(u[3:, :3], 0)
        ray = (u[:3, :3] - np.eye(3)) / np.expm1(1j * pi / 6)
        check(ray, ray.conj().T)
        check(ray @ ray, ray)
        check(np.trace(ray), 1)
        check(ray[0, 0], 2 / 5)
        lines.append(ray[1:, 0] / np.linalg.norm(ray[1:, 0]))
    overlap = float(abs(np.vdot(*lines)) ** 2)
    check(overlap, (13 - sqrt(5)) / 18)
    return dict(settings=count, homes=sim.mesh.n, squared_overlap=overlap)


def native_gram(branches, weights, mark):
    """Directly minimize sum_k ||Z_k K_k - K_k Y||², with one X for all marks."""
    n = len(weights)
    w = np.tile(np.sqrt(weights), n)
    g, a, b = np.zeros((3, n * n, n * n), complex)
    for key, k in branches:
        left = np.kron(k, np.eye(n)) * (w[:, None] / w)
        right = np.kron(np.eye(n), k.T) * (w[:, None] / w)
        if mark is None or key[mark] == 0:
            a += right.conj().T @ right
            b += right.conj().T @ left
            g += left.conj().T @ left
        else:
            g += (right - left).conj().T @ (right - left)
    matrix = g - b.conj().T @ np.linalg.solve(a, b)
    check(matrix, matrix.conj().T)
    return np.linalg.eigvalsh(matrix)


def native_gaps(sim, *, extra=(0, 0), bounds=GAPS):
    """Cross-check the canonical proof using native branches and no canonical frame."""
    weights = np.exp(-law.BETA * np.array([0, 1, 1]))
    gaps = {}
    for peer in (6, 4, 1):
        trial = deepcopy(sim)
        trial.reserve2[[0, peer]] = law.MINIMUM2 + np.asarray(extra)
        trial.energy2 = trial.total()
        trial.check()
        tt, td = [], []
        for bit in (0, 1):
            branches, row = pair_branches(trial, event(trial, (0, peer), bit))
            assert row["outcome"] == "quiet"
            for key, k in branches.items():
                assert len(key) == 2
                t = k.reshape(5, 5, 5, 5) / sqrt(2)
                tt.append((key, t[:3, :3, :3, :3].reshape(9, 9)))
                # D starts in e3. Trace its unrecorded outgoing coordinate.
                td.extend((key, t[:3, j, :3, 3]) for j in (3, 4))
        for name in bounds:
            two = name.startswith("TT")
            mark = None if name.endswith("question") else int(name.startswith("DT"))
            vals = native_gram(
                tt if two else td, np.kron(weights, weights) if two else weights, mark
            )
            dim = 4 if two else 2
            check(vals[:dim], 0)
            if peer == 1:  # axial control admits extra zero modes
                check(vals[dim], 0)
            else:
                assert vals[dim] > float(bounds[name])
                check(vals[dim], gaps.setdefault(name, float(vals[dim])))
    return gaps


def port_blocks(iv, extra=0):
    """Canonical nonaxial turn. Row and column separately preserve the residual line."""
    beta = iv.mpf(1) / 16
    z = [iv.mpf(1), iv.exp(-beta), iv.exp(-beta)]
    phase = [(level + iv.mpf(extra) / 2) * beta for level in (3, 2, 2)]
    p = [iv.exp(-t) for t in phase]
    r = [iv.mpc(iv.cos(t), iv.sin(t)) * iv.sqrt(q) for t, q in zip(phase, p, strict=True)]
    w = [iv.mpc(iv.sqrt(1 - q)) for q in p]
    v = [iv.sqrt(iv.mpf(n) / 5) for n in (2, 3, 0)]
    u = iv.mpc(iv.sqrt(3) / 2 - 1, iv.mpf(1) / 2)
    matrices = [[[f[i] * int(i == j) for j in range(3)] for i in range(3)] for f in (w, r)]
    for t in (u, iv.mpc(u.real, -u.imag)):
        matrices.append(
            [[(iv.mpc(i == j) + t * v[i] * v[j]) * r[j] for j in range(3)] for i in range(3)]
        )
    groups = ((0, 1), (2,))
    parts = [list(product(g, h)) for g, h in product(groups, repeat=2)]
    entries = {}
    for part in parts:
        mass = sum(z[i] for i, j in part if i == j)
        for (i, j), (a, b) in product(part, repeat=2):
            coeffs = [
                iv.mpc(k[a][i].real, -k[a][i].imag) * k[b][j] * iv.sqrt(z[j] / z[b])
                for k in matrices
            ]
            projection = iv.sqrt(z[i] * z[a]) / mass if i == j and a == b else iv.mpf(0)
            entries[(i, j), (a, b)] = (*coeffs, projection)
    return parts, entries, p


def certificate(iv, name, parts, entries, p, *, peer=None, d_extra=0, bounds=GAPS):
    """Positive pivots of the interval Schur complements of L + projection - g I."""

    def conj(z):
        return iv.mpc(z.real, -z.imag)

    if peer is None:
        peer = entries
    d = iv.exp(((3 + iv.sqrt(5)) / 2 - 3 - iv.mpf(d_extra) / 2) / 16)
    g = iv.mpf(bounds[name])
    question = name.endswith("question")
    two = name.startswith("TT")
    count = pivots = 0
    minimum = 1.0
    for blocks in product(parts, repeat=2 if two else 1):
        ids = list(product(*blocks))
        n = len(ids)
        wait, hit, projection, lower = ([[None] * n for _ in ids] for _ in range(4))
        pr = []
        for i, x in enumerate(ids):
            pr.append(iv.mpf(1) if question else d if name == "DT_tick" else p[x[0][1]])
            for j, y in enumerate(ids):
                w, r, u, v, q = entries[x[0], y[0]]
                if two:
                    a, b, s, t, z = peer[x[1], y[1]]
                    f, h = w * (a + b), r * a + (u * t + v * s) / 2
                    q = q * z
                elif name == "DT_tick":
                    f, h = (w + r) * (1 - d), (w + (u + v) / 2) * d
                else:
                    f, h = w, r * (1 - d) + (u + v) * d / 2
                wait[i][j], hit[i][j] = (iv.mpc(0), f + h) if question else (f, h)
                projection[i][j] = q
        for i in range(n):
            for j in range(i + 1):
                # Keep L_ij times pivot j below the diagonal, and D_ii on it.
                value = iv.mpc((2 - pr[i] - g) * (i == j) + projection[i][j])
                value -= wait[i][j] + conj(wait[j][i])
                value -= sum(hit[i][k] * conj(hit[j][k]) / pr[k] for k in range(n))
                value -= sum(lower[i][k] * conj(lower[j][k]) / lower[k][k].real for k in range(j))
                lower[i][j] = value
            assert lower[i][i].real > iv.mpf("0.00002")
            minimum = min(minimum, nextafter(float(lower[i][i].real.a), -inf))
            pivots += 1
        count += 1
    assert pivots == (81 if two else 9)
    return dict(gap=float(bounds[name]), blocks=count, pivots=pivots, smallest_pivot=minimum)


def uniform_bounds(iv):
    assert GAPS["TD_question"] == GAPS["TT_question"] == GAPS["DT_tick"]
    assert GAPS["TD_tick"] == GAPS["TT_tick"]
    b = iv.mpf(1) / 16
    z = 1 + 2 * iv.exp(-b)
    b0, b1 = 1 / z, iv.exp(-b) / z
    overlap = (13 - iv.sqrt(5)) / 18
    correlation = (overlap - b1) / (1 - b1)
    for name, ratio, upper in (
        ("TT_question", 1, QUESTION),
        ("TT_tick", iv.exp(2 * b), TICK),
        ("DT_tick", iv.exp((3 - (3 + iv.sqrt(5)) / 2) * b), QUESTION),
    ):
        k = iv.mpf(13) / 165 * ratio * iv.mpf(GAPS[name]) * (1 - abs(correlation))
        assert 1 / iv.sqrt(1 + k) < iv.mpf(upper)
    return b0, b1


def launch(iv, b0, b1):
    """Binary contrast for any two triplet inputs and a distinct T listener."""
    result = {}
    for n, name in ((0, "stationary_spectators"), (1, "second_question"), (4, "five_T")):
        cases = {}
        for clock, factor in (("questions", QUESTION), ("ticks", TICK)):
            norm = iv.sqrt(2 / b1) / 2
            if n:
                norm *= iv.sqrt((1 / b0) ** (n - 1) * (3 if clock == "ticks" else 1 / b0))
            elif clock == "ticks":
                norm *= iv.sqrt(3 * (b0**2 + 2 * b1**2))
            bound = norm * iv.mpf(factor) ** 120000
            late = norm * iv.mpf(factor) ** 600000
            assert bound < iv.mpf("0.001") and late < iv.mpf("1e-18")
            cases[clock] = dict(
                prefactor=nextafter(float(norm.b), inf),
                at_120000=nextafter(float(bound.b), inf),
                at_600000=nextafter(float(late.b), inf),
            )
        result[name] = cases
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    sim = law.ExponentialRepair(np.ones(20, int), *law.graph())
    sim.reserve2.fill(law.MINIMUM2)
    sim.energy2 = sim.total()
    sim.check()
    iv = MPIntervalContext()
    iv.dps = 34
    blocks = port_blocks(iv)
    return dict(
        question_factor=float(QUESTION),
        tick_factor=float(TICK),
        floor_checks=floor_checks(sim),
        local_gaps=native_gaps(sim),
        certificates={name: certificate(iv, name, *blocks) for name in GAPS},
        launch=launch(iv, *uniform_bounds(iv)),
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Quiet decay calculation changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
