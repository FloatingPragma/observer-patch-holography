"""Check the cost of the meter itself, including refusals on a filled array."""

import json

import numpy as np

from .... import survey
from ... import transport
from ...fixed_fork import fork
from . import meter, routing


def estimate(hits):
    """Energies are contributions per attempted transfer on the active arm."""
    stats = meter.decode(hits)
    paid = (2*hits[..., 1:]/meter.TRIALS-1) @ meter.sine_coefficients()
    success = hits[..., 0]/meter.TRIALS
    failure_cost = np.sum(paid*success[..., ::-1], axis=-1)
    total = paid+failure_cost[..., None]
    error = 2*stats["first_error"]+2*meter.BAND*meter.PAD
    return dict(paid=paid, success=success, failure=failure_cost, active=total, radius=error)


def independent(mus, limit):
    """One-body accounting after the swap with the zero-price store at balance."""
    links, gain = fork.capacity(limit)
    tree = fork.Fork(links, None)
    a = np.diag(tree.modes(gain, 0.)).real
    field = a[1:3]-a[0]
    m = field[1]
    s = meter.nodes(limit)
    energy = np.hypot(m, s)
    weights = meter.weights(mus).T
    # A and B have identical singular measures for these frame-symmetric launches.
    p = weights @ ((1-field[None, :]/energy[:, None])/2)
    change = np.array([1., 0.])-p[..., None]
    terminal = field[None, :, None]*change
    mixing = weights @ (s*s/energy)
    # A failed load can leave a neutral promotion. Its two changed forks
    # can coincide, so report bounds independent of that choice of basis.
    lower = abs(change)
    upper = lower+2*(p*(1-p))[..., None]
    return dict(terminal=terminal, mixing=mixing, trunk_min=gain*lower,
                trunk_max=gain*upper, active=terminal+mixing[:, None, None])


def run():
    data = survey.recover()
    records = {}
    for i, home in enumerate(data.homes):
        part, _ = routing.centred(transport.build(data, i == 0))
        bank = routing.build(part)
        mus = meter.moments(bank.ports.operator(), meter.probes(bank), part.limit)
        rng = np.random.default_rng([2026120202, home, 23, 0])
        hits = meter.records(mus, meter.price_table(part.limit), rng)
        read = estimate(hits)
        check = independent(mus, part.limit)
        if np.max(abs(check["active"]-read["active"])) > read["radius"]:
            raise ValueError("Incomplete work account on the meter branch")
        records[home] = dict(read=read, independent=check)
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, trials=meter.TRIALS, homes=records)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
