"""Both routes, both detector outcomes and independent post-exchange terminal comparisons."""

import numpy as np

from ..pair_guide import plan, source
from ..port_motion import exterior, handover, ports, release
from . import forecast, junction, payment, transport


def alternatives(gates, frame):
    axes = (transport.IDENTITY, *frame)
    return tuple(junction.follow(h, gates, axes) for h in (forecast.EXCHANGE, forecast.RETURN))


def counts(paths, gates, x, rng):
    records = []
    for j in range(12):
        y = gates[transport.facing(j)] @ x
        sum_port, difference = junction.compare(paths, x, y)
        prob = np.array([np.trace(v).real for v in (sum_port, difference)])
        if abs(sum(prob)-1) > 1e-10 or min(prob) < -1e-10:
            raise ValueError("Missing or negative detector output")
        records.append(rng.multinomial(handover.TRIALS, prob.clip(0., 1.)).tolist())
    return records


def receiver(side, z, gates, rng, cal, ref):
    links = ports.links(3 if side else -3)
    op = release.generator(side, links=links, settings=((-2, 1, 3), (-1, 0, 2))[side])
    h = op[:24, :24]
    prep, book = handover.prepare(release.generator(side, links=links)[:24, :24], z)
    x = handover.send(prep)
    a, b, _ = transport.frames()[0]
    paths = alternatives(gates, (a, b))
    paid = payment.wrap(paths)
    repeated = payment.wrap(alternatives(gates, (a, a)))
    plus, minus = junction.compare(paid, x, x)
    rate = float(np.trace(minus).real)
    y = junction.factor(minus/rate)
    # A permanent record of which history occurred removes both cross terms.
    mix = sum(u @ u.conj().T for u, _ in (p.apply(x, x) for p in paid))/4
    no_echo = junction.compare(payment.wrap(paths, echo=False), x, x)[1]/rate
    attempts = [p for p, _ in book["failures"]]+[book["success"]]
    return dict(filter=book, inputs=rng.multinomial(handover.TRIALS, attempts, size=2).tolist(),
                payment=payment.prices(x, x), difference=rate,
                both=book["success"]**2, sum_price=float(np.trace(h @ plus).real),
                difference_price=float(np.trace(h @ minus).real),
                ordinary=counts(paid, gates, x, rng), repeated=counts(repeated, gates, x, rng),
                marked=rng.binomial(handover.TRIALS, float(np.trace(mix).real)),
                no_echo=float(np.trace(h @ no_echo).real),
                marked_work=float(np.trace(h @ payment.marked(minus/rate)).real),
                meter=handover.work(links, y, rng, cal), work=handover.mean(h, y),
                delay=handover.delay(h, y, cal["unit"], rng),
                order=rng.multinomial(handover.TRIALS, handover.orders(h, y)).tolist(),
                flight=handover.terminal(op, y, side, rng, ref))


def run():
    rng = np.random.default_rng(forecast.SEED)
    pair = source.Pair()
    cal = plan.calibrate()
    ref = exterior.reference(rng)
    gates = [transport.turns(ports.links(q)) for q in (-3, 3)]
    rows = []
    for load in plan.LOADS:
        for side in range(2):
            z = release.launch(pair, load, side)[1]
            record = receiver(side, z, gates[side], rng, cal, ref["unit"])
            rows.append(dict(load=load, side=side, **record))
    return dict(trials=handover.TRIALS, seed=forecast.SEED, error=handover.ERROR,
                exposure=payment.duration(), feeds=payment.feeds(), reference=ref, rows=rows)
