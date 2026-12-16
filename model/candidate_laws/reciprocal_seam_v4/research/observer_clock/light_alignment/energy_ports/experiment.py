"""The distributed price reading, field trial and recoil on the registered contacts."""

import json

from ..blank import spectrum
from ..causal_range import signal
from ..impulse import electric, ruler
from ..joined import sector
from ..joint_price import bath
from ..mobile import purchases
from ..return_field import comparison as purchase, reference
from . import cloud, control, limits


def field_source(data, alpha, env, n):
    vacuum, strength = signal.coupling(data, n, alpha)
    if bath.G**2*strength >= .16754:
        raise ValueError("Check cross coupling to excited fields")
    block = bath.G*signal.projected(data, n, vacuum)
    price = sum(env["observers"])/(2*reference.TICKS)
    trial, _, _ = purchase.vacuum_trial(block+purchase.diagonal(price), .17)
    return block, price, trial


def field_bills(data, theta, alpha, env, block, price, trial):
    col = cloud.response(data, theta, alpha, trial)
    ratio = cloud.choose(col, block, trial, price)
    results = {}
    for key, (lo, hi) in env.items():
        full = cloud.bill(col, block, trial, lo, hi, ratio, False)
        half = cloud.bill(col, block, trial, lo, hi, ratio, True)
        full["offers"] = [cloud.offer(full, h, float(limits.LOW), ratio)
                          for h in (.214, .212, .210, .2135)]
        # Separate diagnostic after the frozen half-rate transfer. Keep the ratio
        # and prepare the vacuum column for this price and rate instead.
        mean = (lo+hi)/(2*reference.TICKS)
        slow, _, _ = purchase.vacuum_trial(block/2+purchase.diagonal(mean), .14)
        other = cloud.response(data, theta, alpha, slow)
        local = cloud.bill(other, block, slow, lo, hi, ratio, True)
        results[key] = dict(full=full, half=half, separate=local)
    return dict(mixing=ratio, coupling=col.norm, occupation=col.field, hopping=col.hopping,
                reference=results)


def field_tests(data, theta, alpha, env, n):
    return field_bills(data, theta, alpha, env, *field_source(data, alpha, env, n))


def experiment():
    chart, d, curl, graph, parks = purchases.survey()
    live = graph.copy()
    live.remove_nodes_from(parks)
    signs = sector.prepare(live)
    data = sector.links(chart, live)
    env, _, variation, banks = reference.compare(chart, d, curl, graph, live, parks)
    if (variation*2.6+2e-7 > purchase.PAD/reference.TICKS or
            min(min(lo) for lo, _ in env.values())-purchase.PAD < .123*reference.TICKS):
        raise ValueError("Check static floor and volume uncertainty")
    theta, full = spectrum.axes(chart)
    alpha = full[data.index]
    del full
    paid = purchase.estimates(live, data, theta, alpha, env)
    for half in (False, True):
        _, low, high = limits.setting(half)
        floor = (paid["lower"]+.123)/2 if half else paid["lower"]
        loss = (paid["hopping"]+purchase.ANGLE)/2 if half else 0
        if floor < float(low) or max(row["upper"]-loss for row in paid["rows"].values()) >= high:
            raise ValueError("Check purchase interval")
    field = field_tests(data, theta, alpha, env, len(live))
    del alpha
    pulse = ruler.recover(live)
    points, _, _ = electric.register(pulse, data, sorted(live))
    charts = dict(corners=pulse.points, electric=points)
    controls = {}
    for park, levels in banks["observers"].items():
        controls[park] = control.compare(data, levels.mean(axis=0)/reference.TICKS, charts, park)
    return dict(manifest_sha256=bath.source.waves.step.PIN, active=len(live), modes=len(theta),
                cycles=signs["cycles"], meter=limits.table(), field=field, controls=controls)


if __name__ == "__main__":
    print(json.dumps(experiment(), allow_nan=False, indent=2))
