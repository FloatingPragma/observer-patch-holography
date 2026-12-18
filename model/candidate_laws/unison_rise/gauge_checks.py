"""Numerical checks of the *conditional* five-level implementation in GAUGE.md.

Run as a module for a JSON summary on stdout. Quiet supplies the contacts,
triggers, sign support, shared receipt and a mass check on the programmed
angles. This compares implementations. It cannot identify extra controls by
observing the ordinary signs. The fixed-angle Unison sampler is never called.
"""

from itertools import product
import json

import numpy as np

from ..chime import ports, sphere
from ..unison.ports import active
from . import candidate, probe, receive, roll


def _same(x, y):
    error = float(np.max(np.abs(x - y)))
    if not np.isfinite(error) or error > 3e-11:
        raise AssertionError(f"failed hand identity, discrepancy {error}")
    return error


def phases(surface, du, wave):
    """Replay the declared increment and cross-check it against the delivered wave."""
    start = next(v[3] for v in candidate.RUNS if v[0] == "quiet")
    q, p = candidate.STARTS[start]
    angles = []
    for _ in wave:
        q, p, area, halt = roll.step(q, p, du)
        if halt:
            raise ValueError("unexpected idle clock")
        angles.append(candidate.MU * area)
    angles = np.array(angles)
    m2, err = probe._analyse(surface, wave)[:2]
    defect = abs(m2[:, 0] - (angles / (candidate.MU * du)) ** 2)
    if np.any(defect > err[:, 0]):
        raise ValueError("phase incompatible with the measured mass")
    return angles, float(np.max(defect))


def ordered(angles):
    """Keep all three local contacts in order. Only slide the commuting phase."""
    paths = np.array(list(product(range(3), repeat=4)))
    n, x, y, z = paths.T
    turns = [active.R[x, n], active.R[y, x], active.R[z, y]]
    transport = active.R[z, n]
    _same(transport, turns[2] @ turns[1] @ turns[0])
    _same(transport @ active.V[n], active.V[z])
    _same(transport.conj().transpose(0, 2, 1) @ transport, active.EYE)
    trigger = np.any(paths[:, 1:] != paths[:, :-1], axis=1)
    reverse = trigger & (z == n)
    maximum = 0.0
    for theta in angles:
        U = active.equal(theta)
        expected = transport @ U
        for slot in range(4):
            # These schedules never interchange two contacts at the same home.
            total = active.EYE
            for op in turns[:slot] + [U] + turns[slot:]:
                total = op @ total
            maximum = max(maximum, _same(total, expected))
        relative = np.diag([1, np.exp(-1j * theta)])
        _same(expected @ active.V[n], np.exp(0.4j * theta) * active.V[z] @ relative)
        # Both possible analyzer axes. This is a one-write conditional check.
        ket = (expected @ active.PLUS[n, :, None])[:, :, 0]
        pos = abs((active.KETS[:, z].conj() * ket).sum(axis=2)) ** 2
        _same(pos, (1 + np.array([np.cos(theta), -np.sin(theta)])[:, None]) / 2)
    return dict(
        words=len(paths),
        triggered=int(sum(trigger)),
        return_triggers=int(sum(reverse)),
        placements=len(paths) * 4 * len(angles),
        max_operator_error=maximum,
    )


def transport_check():
    """Change local frames inside the port group. Bare frame transport is flat."""
    G = np.stack([ports.pulse(i, 0.73) @ ports.pulse(i + 4, -0.45) for i in range(3)])
    R = G[:, None] @ active.R @ G.conj().transpose(0, 2, 1)[None, :]
    V = G @ active.V
    for i, j, k in product(range(3), repeat=3):
        _same(R[i, j] @ V[j], V[i])
        _same(R[i, k] @ R[k, j], R[i, j])
    # Rechart a finite pulse as well as its two endpoints. Recharting just
    # the carrier while keeping a physical analyzer fixed can change a sign.
    word = ports.pulse(1, 0.83) @ ports.pulse(8, -0.61)
    broken = []
    for i, j in product(range(3), repeat=2):
        ref = active.R[i, j] @ word @ active.PLUS[j]
        ket = R[i, j] @ (G[j] @ word @ G[j].conj().T) @ G[j] @ active.PLUS[j]
        _same(ket, G[i] @ ref)
        for analyzer in active.KETS[:, i]:
            p = abs(np.vdot(analyzer, ref)) ** 2
            _same(abs(np.vdot(G[i] @ analyzer, ket)) ** 2, p)
            broken.append(abs(abs(np.vdot(analyzer, ket)) ** 2 - p))
    return dict(
        frame_triples=27,
        common_frame_signs=18,
        unmatched_analyzer_max_shift=float(max(broken)),
    )


def sharp_checks():
    """Check all certain matrix units. The pair follows by tensoring local units."""
    previous = active.certain()  # 75 load units and 6*(1+16) conditional sign units
    if previous["matrix_units"] != 177:
        raise AssertionError("changed sharp partitions")
    spin = 0
    for v in [
        np.array([1, 1]) / np.sqrt(2),
        np.array([1, 1j]) / np.sqrt(2),
        np.array([1, 0]),
    ]:
        p = active.ray(v)
        ps = [p, np.eye(2) - p]
        for i, x in enumerate(ps):
            branches = ports.sharp_record(ps, x)
            _same(branches[i], x)
            _same(branches[1 - i], 0)
            spin += 1
    # Reset on a certain minus input destroys its stored word.
    reset = active.ray(active.PLUS[0])
    minus = active.sharp(active.ray(active.EYE[1]), 0, 0)[1]
    _same(np.trace(minus @ reset), 0)
    return dict(
        load_units=75,
        pair_by_tensor=75**2,
        sign_units=102,
        probe_units=spin,
        minus_twist_fidelity=previous["twisted_fidelity"],
        minus_reset_fidelity=0,
    )


def probes(angles, du):
    """A separate doublet realizes the probe Hamiltonians without crossing blocks."""
    maximum = 0.0
    for theta in angles:
        for bias in (0, candidate.MU * candidate.BIAS * du):
            x = np.array([bias, 0, theta]) / 4
            unitary = ports.drive(ports.M @ x)
            _same(unitary[:3, :3], np.eye(3))
            _same(unitary[:3, 3:], 0)
            state = unitary[3:, 3:] @ (
                np.array([1, 0]) if bias else np.ones(2) / np.sqrt(2)
            )
            xy = 2 * state[0].conj() * state[1]
            z = abs(state[0]) ** 2 - abs(state[1]) ** 2
            expected = candidate.expectations(theta, bias)
            got, want = (
                (np.array([xy.real, z]), expected[2:])
                if bias
                else (np.array([xy.real, xy.imag]), expected[:2])
            )
            maximum = max(maximum, _same(got, want))
    return dict(settings=2 * len(angles), max_mean_error=maximum)


def replay(log, all_signs, seal, angles):
    """Compare the actual conditional sign law through all transfers and idle seals."""
    n = len(log["faces"])
    loads = np.asarray(log["initial_loads"])
    if len(angles) != log["passes"] or all_signs.shape != (max(seal), n):
        raise ValueError("invalid history length")
    codes = sphere._codes(log).reshape(n, len(angles), 3)
    hand = active.PLUS[loads].astype(complex)
    phase = np.zeros(n)
    axis = np.arange(n) % 2
    reads = moves = returns = 0
    worst = 0.0
    for t, sign in enumerate(all_signs):
        if t < len(angles):
            phase += angles[t]
            hand = hand @ active.equal(angles[t]).T
            start = loads
            ask = np.zeros(n, dtype=bool)
            for contact in codes[:, t].T:
                if not np.array_equal(contact // 27, loads):
                    raise ValueError("incorrect load sequence")
                after = contact // 3 % 3
                ask |= after != loads
                moves += int(np.count_nonzero(after != loads))
                hand = (active.R[after, loads] @ hand[..., None])[..., 0]
                loads = after
            returns += int(np.sum(ask & (start == loads)))
            reads += int(ask.sum())
        else:
            ask = seal == t + 1  # No additional clock increment during delivery.
        if not np.array_equal(abs(sign), ask):
            raise ValueError("incorrect sign trigger")
        p = abs((active.KETS[axis, loads].conj() * hand).sum(axis=1)) ** 2
        reference = (1 + np.where(axis, -np.sin(phase), np.cos(phase))) / 2
        worst = max(worst, _same(p, reference))
        if np.any(np.where(sign == 1, reference, 1 - reference)[ask] <= 0):
            raise ValueError("impossible sign")
        phase[ask] = 0
        hand[ask] = active.PLUS[loads[ask]]
    return dict(
        active_signs=reads,
        seal_signs=n,
        moves=moves,
        return_triggers=returns,
        max_probability_error=worst,
    )


def audit():
    log, _, hands, receipts, lab = receive.load("quiet")
    surface, du, active_rows, _, wave = receive.laboratory(log, lab)
    if not active_rows.all():
        raise ValueError("expected an uninterrupted quiet trial")
    angles, mass_error = phases(surface, du, wave)
    # Incoming packets contain all active signs. Seal signs stay local, so
    # use the full set of individually committed histories for those alone.
    with np.load(receive.ROOT / "quiet" / "lab.npz", allow_pickle=False) as book:
        full, seal = book["hand"], book["seal"]
    np.testing.assert_array_equal(full[: len(hands)], hands)
    return dict(
        receipts=receipts,
        intervals=len(angles),
        max_mass_squared_difference=mass_error,
        ordering=ordered(np.r_[0.0, angles]),
        algebra=ports._algebra(),
        frames=transport_check(),
        sharp=sharp_checks(),
        probes=probes(angles, du),
        conditional=replay(log, full, seal, angles),
    )


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, allow_nan=False))
