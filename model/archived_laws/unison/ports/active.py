"""Compile the Unison hand, replay its writes and test a conditional port menu."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, schur

from ...chime import ports as gauge, sphere
from .. import reader, versions

EYE = np.eye(5)
THETA = versions.THETA


def same(a, b):
    np.testing.assert_allclose(a, b, atol=2e-11, rtol=0)


def ray(v):
    return np.outer(v, v.conj())


def equal(theta):
    return gauge.drive(np.full(12, theta / 10))


def compile_turn(turn):
    """Compile one SU(3) x SU(2) reorientation to twelve real settings."""
    pieces = []
    for block in (turn[:3, :3], turn[3:, 3:]):
        d, z = schur(block, output="complex")
        angles = np.angle(np.diag(d))
        angles[0] -= 2 * np.pi * np.rint(angles.sum() / (2 * np.pi))
        pieces.append((z * angles) @ z.conj().T)
    flat = gauge.H.reshape(12, 25)
    target = block_diag(*pieces).ravel()
    settings = np.linalg.solve((flat.conj() @ flat.T).real, (flat.conj() @ target).real)
    same(gauge.drive(settings), turn)
    return settings


def frame(n):
    t = n * np.pi / 3
    c, s = np.cos(t), np.sin(t)
    return block_diag(np.roll(np.eye(3), n, axis=0), [[c, -s], [s, c]])


F = np.array([frame(n) for n in range(3)])
V = F[:, :, [0, 3]]
PLUS = V @ (np.ones(2) / np.sqrt(2))
KETS = np.array([V @ (np.array([1, 1j**axis]) / np.sqrt(2)) for axis in (0, 1)])
R = np.array([[gauge.drive(compile_turn(f @ g.T)) for g in F] for f in F])
U = equal(THETA)


def sharp(hand, load, axis):
    """The two subnormalized post-read hands, before the separate reset."""
    p = ray(KETS[axis, load])
    return gauge.sharp_record([p, EYE - p], hand)


def write(hand, load, outgoing, axis, seal=False, program=None):
    """One admitted local write given the original three outcomes, or a delivery.

    Return (sign, subnormalized hand after write) branches. An optional program
    is a sequence of additional port settings just before an existing read.
    """
    if len(outgoing) not in (0, 3) or (seal and len(outgoing)):
        raise ValueError("three contacts or a delivery")
    if load not in range(3) or axis not in (0, 1):
        raise ValueError("bad load or basis")
    turn, ask = U, seal
    for new in outgoing:
        if load not in range(3) or new not in range(3):
            raise ValueError("bad load")
        ask = ask or new != load
        turn = R[new, load] @ turn
        load = new
    if program is not None:
        if not ask:
            raise ValueError("calibration requires an existing read")
        for settings in program:
            turn = gauge.drive(settings) @ turn
    after = turn @ hand @ turn.conj().T
    if not ask:
        return [(0, after)]
    branches = sharp(after, load, axis)
    return [(s, np.trace(b).real * ray(PLUS[load])) for s, b in zip((1, -1), branches)]


def replay(level):
    log, tape = reader.read(level)
    reader.verify(log, tape)
    with np.load(reader.ROOT / str(level) / "versions.npz") as saved:
        book = dict(saved)
    versions.audit(log, tape, book)
    loads = np.asarray(log["initial_loads"])
    n, T = len(loads), log["passes"]
    axis = np.arange(n) % 2
    codes = sphere._codes(log).reshape(n, T, 3)
    hand = PLUS[loads].astype(complex)
    gaps = np.zeros(n, int)
    reads = steps = moves = 0
    for t, outcome in enumerate(book["hand"]):
        active = t < book["seal"]
        hand[active] = hand[active] @ U.T
        gaps[active] += 1
        steps += int(active.sum())
        if t < T:
            ask = versions.changes(codes[:, t])
            for contact in codes[:, t].T:
                same(loads, contact // 27)
                new = contact // 3 % 3
                moves += int((new != loads).sum())
                hand = (R[new, loads] @ hand[..., None])[..., 0]
                loads = new
        else:
            ask = t + 1 == book["seal"]
        same(abs(outcome), ask)
        p = abs((KETS[axis, loads].conj() * hand).sum(1)) ** 2
        same(p[active], ((1 + np.cos(gaps * THETA + axis * np.pi / 2)) / 2)[active])
        if np.any(np.where(outcome == 1, p, 1 - p)[ask] < 1e-12):
            raise AssertionError("impossible sign")
        reads += int(ask.sum())
        hand[ask] = PLUS[loads[ask]]
        gaps[ask] = 0
    return dict(
        level=level,
        passes=T,
        writes=steps,
        transfers=moves,
        reads=reads,
        seal_reads=n,
        active_digest=sha256(book["active_root"].tobytes()).hexdigest(),
    )


def complete(v):
    cols = [np.asarray(v, complex)]
    for e in np.eye(len(v), dtype=complex):
        for u in cols:
            e -= u * np.vdot(u, e)
        if np.linalg.norm(e) > 1e-10:
            cols.append(e / np.linalg.norm(e))
    m = np.stack(cols, axis=1)
    m[:, -1] /= np.linalg.det(m)
    return m


def pair(u, v):
    return block_diag(complete(u), complete(v))


def rays(k):
    basis = list(np.eye(k))
    return basis + [
        (a + z * b) / np.sqrt(2) for a, b in combinations(basis, 2) for z in (1, 1j)
    ]


def pairs():
    c, w = rays(3), rays(2)
    return [(a, w[0]) for a in c] + [(c[0], b) for b in w[1:]]


def extract(p):
    minus, plus, neg, pos = p.transpose(2, 0, 1)
    return 2 * (minus - plus) / np.sin(np.pi / 3) - (neg - pos)


def calibrate():
    """Follow-up sign counts conditional on the measured Level 0 home 8 prefix."""
    log, _ = reader.read(0)
    events = sphere.events(log, 8)[:3]
    start = events[0][3]
    path = [e[5] for e in events]
    end = path[-1]
    assert end != start
    c, w = V[end, :3, 0], V[end, 3:, 1]

    def prob(program):
        data = write(ray(PLUS[start]), start, path, 0, program=program)
        return np.trace(data[0][1]).real

    baseline = prob(None)
    same(baseline, (1 + np.cos(THETA)) / 2)
    twisted = prob([np.full(12, np.pi / 10)])
    same(twisted, 1 - baseline)
    frozen = abs(np.vdot(KETS[0, end], U @ PLUS[start])) ** 2
    angles = [-np.pi / 3, np.pi / 3, -np.pi / 2, np.pi / 2]
    p = np.empty((12, 12, 4))
    muted = np.empty((12, 1, 4))
    for i, (a, b) in enumerate(pairs()):
        before = compile_turn(pair(a, b) @ pair(c, np.exp(-1j * THETA) * w).conj().T)
        after = compile_turn(pair(c, w) @ pair(a, 1j * b).conj().T)
        muted[i, 0, :] = prob([before, np.zeros(12), after])
        for j in range(12):
            for k, t in enumerate(angles):
                p[i, j, k] = prob([before, np.eye(12)[j] * t, after])
    response = extract(p)
    target = [
        (a.conj() @ gauge.P[:, :3, :3] @ a + b.conj() @ gauge.Q[:, 3:, 3:] @ b).real
        for a, b in pairs()
    ]
    same(response, target)
    seed, shots = 8321, 2**20
    rng = np.random.default_rng(seed)
    counts = rng.binomial(shots, np.clip(p, 0, 1))
    mute_counts = rng.binomial(shots, np.clip(muted, 0, 1))
    same(extract(muted), 0.0)
    control = np.concatenate([counts[:, :11], mute_counts], axis=1)
    control_sigma = np.linalg.svd(extract(control / shots), compute_uv=False)[-1]
    observed = extract(counts / shots)
    sigma = np.linalg.svd(observed, compute_uv=False)[-1]
    error = (
        12
        * (4 / np.sin(np.pi / 3) + 2)
        * np.sqrt(np.log(2 * (p.size + muted.size) / 0.05) / (2 * shots))
    )
    assert sigma > error > control_sigma
    return dict(
        level=0,
        home=8,
        version=1,
        contacts=events,
        native_plus=baseline,
        load_kick_plus=twisted,
        omit_transport_plus=frozen,
        omit_clock_plus=abs(np.vdot(KETS[0, end], R[end, start] @ PLUS[start])) ** 2,
        angles=angles,
        shots_per_setting=shots,
        seed=seed,
        plus_counts=counts.tolist(),
        muted_port_11_plus_counts=mute_counts.tolist(),
        muted_estimated_min_singular=control_sigma,
        simulated_conditional_followup=True,
        exact_min_singular=np.linalg.svd(response, compute_uv=False)[-1],
        estimated_min_singular=sigma,
        error_bound_95=error,
        lower_95=sigma - error,
    )


def certain():
    """Matrix units test every certain input including coherences."""
    count = 0

    def test(ps):
        nonlocal count
        for k, p in enumerate(ps):
            basis = np.linalg.eigh(p)[1][:, -round(np.trace(p).real) :].T
            for a in basis:
                for b in basis:
                    x = np.outer(a, b.conj())
                    out = gauge.sharp_record(ps, x)
                    same(out[k], x)
                    same(np.delete(out, k, axis=0), 0)
                    count += 1

    test([np.kron(ray(e), EYE) for e in np.eye(3)])
    for ket in KETS.reshape(-1, 5):
        test([ray(ket), EYE - ray(ket)])
    # A twist in the rank-four minus outcome passes immediate repetition.
    state = (EYE[1] + EYE[2]) / np.sqrt(2)
    flip = EYE - 2 * ray(EYE[1])
    minus = sharp(ray(state), 0, 0)[1]
    wrong = flip @ minus @ flip
    same(sharp(wrong, 0, 0)[1], wrong)
    same(np.trace(minus @ wrong), 0)
    return dict(matrix_units=count, twisted_minus_repeat=1, twisted_fidelity=0)


def certificate():
    same(U, np.diag(np.exp(1j * THETA * np.array([0.4] * 3 + [-0.6] * 2))))
    for n in range(3):
        for m in range(3):
            same(R[m, n] @ V[n], V[m])
    return dict(
        algebra=gauge._algebra(),
        certain=certain(),
        baseline=[replay(n) for n in range(4)],
        calibration=calibrate(),
    )


if __name__ == "__main__":
    record = certificate()
    Path(__file__).with_name("certificate.json").write_text(
        json.dumps(record, indent=2) + "\n"
    )
