"""Single-holder histories reconstruct local action derivatives and switch flux."""

from hashlib import sha256
import json
from math import log
from pathlib import Path

import numpy as np

from . import duration_source as d
from . import area_action as a
from . import volume_response as v
from ...research.free_records.box import cli
from ...runner import check

EYE = a.IDENTITY
STEP = 1 / 8


def observables():
    x, y = [a.lift(a.ODD, j) for j in (0, 1)]
    first, second = EYE - 2 * x, EYE - 2 * y
    z = (EYE - first @ second @ first) / 2
    order = (second @ first - first @ second) / (2j)
    return x, y, z, order


def binary(rho, u, resolve_no=False):
    """First and last questions on 16. Optionally mark both colours inside no."""
    rays = tuple(v.settings())
    total = 0.0
    for i, ray in enumerate(rays):
        basis = 3 * (i // 3)
        other = [rays[k] for k in range(basis, basis + 3) if k != i]
        loc = [np.kron(np.eye(3), np.kron(t, np.eye(3))) for t in [ray, *other]]
        yes = loc[0]
        no = EYE - yes
        for p in [yes, *(loc[1:] if resolve_no else [no])]:
            total += a.mean(u @ p @ rho @ p @ u.conj().T, yes if p is yes else no) / 12
    return total


def local(rho, visits):
    u, w = visits
    trial = rho
    rates = []
    for gate in (u, w, u):
        rates.append(d.repeat(trial, gate))
        trial = gate @ trial @ gate.conj().T
    return np.array([*rates, binary(rho, w @ u), binary(rho, u @ w @ u)])


def decode(records):
    x, p1, p2 = 3 - 4 * records[:3]
    y = p2 + (p1 - x) / 2
    h = 24 * records[3] - 16 + x + y + 4 * p1
    if len(records) == 4:
        z = h / 7
        excluded = 0.0
    else:
        k = 48 * records[4] - 28 + 7 * x - y + 4 * p1
        z = (3 * h - k) / 4
        excluded = (7 * z - h) / 9
    return np.array([x, y, z, 2 * p1 - y - z, excluded])


def comparisons(rho):
    # Simultaneous same-colour test at endpoints, then a controlled permutation.
    same = sum(a.mean(rho, np.kron(t, np.kron(np.eye(3), t))) for t in v.settings()) / 4
    x, y, _, _ = observables()
    ba = (EYE - 2 * y) @ (EYE - 2 * x)
    ports = []
    for sign in (1, -1):
        m = (EYE - 1j * sign * ba) / 2
        ports.append(a.mean(rho, m.conj().T @ m))
    return same, ports


def trial(rho, visits, g):
    assert abs(np.trace(rho) - 1) < 1e-14 and np.linalg.eigvalsh(rho)[0] > -1e-14
    reads = local(rho, visits)
    inferred = decode(reads)
    x, y, z, order, excluded = inferred.tolist()
    true = [a.mean(rho, op) for op in (*observables(), EYE - a.triple())]
    np.testing.assert_allclose(inferred, true, rtol=0, atol=2e-13)
    if abs(excluded) < 1e-13:
        np.testing.assert_allclose(decode(reads[:4]), true, rtol=0, atol=1e-13)
    same, ports = comparisons(rho)
    np.testing.assert_allclose(
        [1 - 2 * same, ports[0] - ports[1]], [z, order], rtol=0, atol=2e-13
    )
    q = (3 * x + 3 * y + z + order) / 7
    flow = (z - y + order) / 2
    overlap = x + y - 2 * q
    previous, current = y, x
    history = []
    live = rho
    for n in range(9):
        actual = a.mean(a.pair(live, n % 2), a.ODD)
        assert abs(current - actual) < 1e-12
        following = (7 * q - 3 * current - 2 * previous) / 2
        if n == 0:
            assert abs(following - y - flow) < 1e-12
        history.append(actual)
        previous, current = current, following
        gate = visits[n % 2]
        live = gate @ live @ gate.conj().T
    # The pulse at 0 on an independent copy measures B before or after A.
    # Use B on a new A-first readout copy only after aligning the next A.
    states = [rho, visits[0] @ rho @ visits[0].conj().T]
    # At the first stop, also passing B preserves the B sign.
    states[1] = visits[1] @ states[1] @ visits[1].conj().T
    pulse = [v.detect(a.pair(t, 1), 1, visits)[-1].tolist() for t in states]
    assert (
        abs(4 * ((pulse[1][1] - pulse[1][0]) - (pulse[0][1] - pulse[0][0])) - flow)
        < 1e-12
    )
    return dict(
        one_visit_repeats=reads[:3].tolist(),
        two_three_visit_agreement=reads[3:].tolist(),
        resolve_no_agreement=binary(rho, visits[1] @ visits[0], True),
        reconstructed=inferred.tolist(),
        endpoint_same=same,
        order_ports=ports,
        pulse_at_zero_control_tag=pulse,
        active_sign_history=history,
        common=q,
        boundary=(2 / 7) * (x - y),
        overlap=overlap,
        first_transfer=flow,
        transfer_in_phase=2 * g * flow,
        slope_at_start=g * order,
        slope_at_end=g * (z - y),
    )


def directions(visits):
    p = a.triple()
    ref = p / 26
    x, y, z, j = observables()
    moves = [p @ v0 @ p - 8 * ref for v0 in (x, y, z)]
    outer = (moves[0] + moves[1] + 11 * moves[2]) / 60
    order = j / 12
    driver = (x - d.setup(visits)[1]) / d.NORM
    return ref, order, outer - order, driver


def read(mounted=False):
    raw = Path(d.__file__).with_suffix(".json").read_bytes()
    parent = json.loads(raw)
    check(d.read(mounted), parent)
    g = parent["g"]
    visits = a.layer_matrices()
    ref, order, hidden, driver = directions(visits)
    rows = {}
    for name, rho in (
        ("reference", ref),
        ("current_plus", ref + STEP * order),
        ("current_minus", ref - STEP * order),
        ("hidden_plus", ref + STEP * hidden),
        ("hidden_minus", ref - STEP * hidden),
        ("previous_transverse", ref + v.STEP * driver),
        ("full_mixture", EYE / 27),
    ):
        rows[name] = trial(rho, visits, g)
    return dict(
        **{
            k: parent[k] for k in ("release", "seed", "manifest_sha256", "holders", "g")
        },
        duration_source_sha256=sha256(raw).hexdigest(),
        step=STEP,
        trials=rows,
        after_A_entropy_slope=log(9 / 8) / 2,
        required_radius_per_count_duration_if_uniform=parent[
            "required_radius_per_count_duration_if_uniform"
        ],
        proper_area=None,
        physical_stress=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
