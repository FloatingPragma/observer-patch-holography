"""Current and code tests for one settled v4 contact and a priced reference."""

from itertools import combinations
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.particles.standard_model.gauge_mass_constraints import (
    port_service,
)
from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.current_epoch import probe_blades
from .dynamics import PHASE_DENOMINATOR, RATE, WORK_PER_PHASE, Sector

LABELS = (1, 2, 3, 4, 5)
Q = np.array([CHARGE_THIRDS[i] for i in LABELS])
TOL = 1e-11


def reference(i):
    """Four held stocks, outward links along the chain starting at A."""
    tail = tuple(j for j in LABELS if j != i)
    flux = tuple(
        int(v) for v in np.cumsum([CHARGE_THIRDS[j] for j in (i,) + tail])[:-1]
    )
    return tail, flux


def reference_prices():
    return np.array([int(np.dot(f, f)) for _, f in map(reference, LABELS)])


def route(n, edge=(0, 1)):
    """Price each held arm and propagate its active sector on A--B."""
    a, b = edge
    columns = []
    for i in LABELS:
        link = swap_term(i, 0, 0)
        assert (link.left, link.right, link.flux) == (0, i, -CHARGE_THIRDS[i])
        _, held = reference(i)
        s = Sector(edges=(edge,), labels={a: i, b: 0}, flux=(0,))
        assert dict(zip(s.owners, s.exterior, strict=True)) == {
            a: CHARGE_THIRDS[i],
            b: 0,
        }
        words = [s.initial, s.initial[::-1]]
        ids = [s.words.index(w) for w in words]
        assert len(s.words) == 2 and [s.fluxes[k][0] for k in ids] == [0, link.flux]
        columns.append(
            s.evolve(n)[ids] * np.exp(-1j * n * np.dot(held, held) / PHASE_DENOMINATOR)
        )
    return np.asarray(columns).T


def probabilities(a, mark):
    """Unconditional Bell pass and mismatch in a branch with amplitudes a."""
    rho = np.outer(a, a.conj()) * mark / 5
    passed = float(rho.sum().real / 5)
    total = float(np.trace(rho).real)
    return dict(pass_joint=passed, miss_joint=total - passed, total=total)


def read(n):
    hold, arrival = route(n)
    placements = [route(n, e) for edge in CELL_SEAMS for e in (edge, edge[::-1])]
    assert np.max(abs(np.asarray(placements) - [hold, arrival])) < TOL
    # Each receiver may undo the known diagonal phases on its sharp branch.
    clean = np.ones((5, 5))
    pinched = Q[:, None] == Q[None, :]
    p = abs(arrival) ** 2
    active_field = WORK_PER_PHASE * p * Q**2 / PHASE_DENOMINATOR
    exchange = WORK_PER_PHASE * RATE * (1 - 2 * (arrival * hold.conj()).real)
    np.testing.assert_allclose(
        active_field + exchange, WORK_PER_PHASE * RATE, atol=TOL, rtol=0
    )
    held_work = WORK_PER_PHASE * reference_prices() / PHASE_DENOMINATOR
    minimum = float(min(p))
    assert minimum > 0
    dressed = probabilities(abs(arrival), clean)
    bare = probabilities(abs(arrival), pinched)
    # A general conclusive inverse must undo the unequal singular values.
    filt = np.sqrt(minimum) / arrival
    assert max(abs(filt)) <= 1 + TOL
    np.testing.assert_allclose(filt * arrival, np.full(5, np.sqrt(minimum)), atol=TOL)
    return dict(
        comparisons=n,
        isolated_orientations=len(placements),
        moved=p.tolist(),
        mean_work=dict(
            active_field=float(active_field.mean()),
            exchange=float(exchange.mean()),
            held_field=float(held_work.mean()),
            total=float((active_field + exchange + held_work).mean()),
        ),
        arrived=dressed,
        stayed=probabilities(abs(hold), clean),
        no_link=bare,
        dressed_given_arrival=dressed["pass_joint"] / dressed["total"],
        bare_given_arrival=bare["pass_joint"] / bare["total"],
        uncorrected=probabilities(arrival, clean),
        price_omitted=probabilities(
            np.exp(-1j * n * reference_prices() / PHASE_DENOMINATOR) * abs(arrival),
            clean,
        ),
        conclusive=dict(
            success=minimum,
            arrival_refused=dressed["total"] - minimum,
            no_arrival=1 - dressed["total"],
            bare_given_success=probabilities(filt * arrival, pinched)["pass_joint"]
            / minimum,
            mark_label_given_success=probabilities(filt * arrival, np.eye(5))[
                "pass_joint"
            ]
            / minimum,
        ),
    )


def current():
    """Distinguish charge effects, reversible controls and supplied port turns."""
    blades = np.asarray([np.array(b, complex) for _, b in probe_blades()])

    def responses(h):
        return np.einsum("kij,pji->kp", blades, h).real / 5

    def rank(m):
        return int(np.linalg.matrix_rank(m, tol=TOL))

    def flatten(h):
        z = h.reshape(len(h), -1)
        return np.c_[z.real, z.imag]

    # Resolve both endpoints and the link, including every refusal.
    hold, arrival = route(1)
    resolved = [np.diag(abs(arrival) ** 2 * (Q == q)) for q in sorted(set(Q))]
    effects = [*resolved, np.diag(abs(hold) ** 2)]
    np.testing.assert_allclose(sum(effects), np.eye(5), atol=TOL)
    # Supplied 12-port control from the oriented cell. Recompute all slopes.
    h = np.asarray(port_service())
    centre = h.mean(axis=0)
    np.testing.assert_allclose(centre, np.diag([1 / 3] * 3 + [-1 / 2] * 2), atol=TOL)
    comm = np.asarray([1j * (a @ b - b @ a) for a, b in combinations(h, 2)])
    response = responses(h)
    turns = responses(comm)
    coeff = np.linalg.lstsq(response, turns, rcond=None)[0]
    residual = np.max(abs(coeff.T @ h.reshape(12, -1) - comm.reshape(66, -1)))
    assert residual < TOL
    charge_comm = h * (Q[:, None] - Q[None, :])
    weak = h[:, 3:, 3:] + np.eye(2) / 2
    spin = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]) / 2
    axes = 2 * np.einsum("pij,kji->pk", weak, spin).real
    np.testing.assert_allclose(axes.T @ axes, 4 * np.eye(3), atol=TOL)
    np.testing.assert_allclose(
        [spin[0] @ spin[1] - spin[1] @ spin[0]], [1j * spin[2]], atol=TOL
    )
    casimir = np.sum(spin @ spin, axis=0)
    np.testing.assert_allclose(casimir, 0.75 * np.eye(2), atol=TOL)
    return dict(
        signed_charge=Q.tolist(),
        link_given_arrival=(-Q).tolist(),
        resolved_effect_rank=rank(flatten(np.asarray(effects))),
        traceless_rank=rank(responses(effects)),
        supplied_port_control=dict(
            probes=len(blades),
            rank=rank(response),
            centre_removed=rank(responses(h - centre)),
            bracket_pairs=len(comm),
            bracket_rank=rank(turns),
            closure_max_error=float(residual),
            fixed_flux_dimension=rank(response) - rank(flatten(charge_comm)),
            weak_casimir=float(casimir[0, 0].real),
        ),
    )


def run():
    return dict(
        reference_prices_over_108=reference_prices().tolist(),
        current=current(),
        trials=[read(1), read(2)],
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
