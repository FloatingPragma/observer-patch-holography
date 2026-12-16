"""Check both field flags and resolve the charge displacement on the cancellation control."""

import json
from math import ceil, log, log1p

import numpy as np

from ..blank import spectrum
from ..energy_ports import cloud, experiment as ports
from ..impulse import electric, ruler
from ..joined import sector
from ..joint_price import bath
from ..mobile import purchases
from ..return_field import comparison, localization, reference
from . import gap, motion, pulse


def refusal(h, v, u, offset, coupling):
    """Bounds for every input in the affordable subspace, conditional on purchase."""
    if not offset < h < min(v, u) or coupling <= 0:
        raise ValueError("Both compressed floors must exceed the offer")
    p = (u-h)**2/(coupling+(u-h)**2)
    q = (v-h)**2/(v-offset+(v-h)**2)
    if p+q > 1:
        raise ValueError("Incompatible bounds on successful inputs")
    reject = 4*min(p*(1-p), q*(1-q))
    return dict(minimum=p, excited=q, reject=reject, erased=reject/2,
                accepts=ceil(log(.005/6)/log1p(-reject)))


def experiment():
    chart, d, curl, graph, parks = purchases.survey()
    live = graph.copy()
    live.remove_nodes_from(parks)
    signs = sector.prepare(live)
    data = sector.links(chart, live)
    env, _, variation, banks = reference.compare(chart, d, curl, graph, live, parks)
    floor = np.minimum.reduce([lo for lo, _ in env.values()])-comparison.PAD
    scalar = localization.ground(live, floor)/reference.TICKS
    if (variation*2.6+2e-7 > comparison.PAD/reference.TICKS or scalar < gap.SCALAR
            or min(floor)/reference.TICKS < .123 or gap.COUPLING < .16754):
        raise ValueError("Check controller and scalar comparison")
    theta, full = spectrum.axes(chart)
    alpha = full[data.index]
    del full
    result = gap.certify(data, len(live), theta, alpha, floor/reference.TICKS)
    result["minimum_at_218"] = (result["excited"]-.218)**2 / (
        gap.COUPLING+(result["excited"]-.218)**2)
    source = ports.field_source(data, alpha, env, len(live))
    trial = ports.field_bills(data, theta, alpha, env, *source)
    if result["price"] < float(pulse.FIELD):
        raise ValueError("Check full field floor")
    test_pulse = pulse.comparison_test(data, alpha, env, source[-1], floor/reference.TICKS)
    del alpha
    setting = {}
    for key, row in trial["reference"].items():
        cost = row["full"]
        h = float(pulse.CREDIT)
        offer = cloud.offer(cost, h, result["price"], trial["mixing"])
        if offer["original"] <= 0:
            raise ValueError("No certified source for the repeat test")
        test = refusal(h, cost["vacuum"], result["excited"], gap.OFFSET, gap.COUPLING)
        setting[key] = dict(upper=cost["upper"], vacuum=cost["vacuum"], offer=offer, sign=test,
                            attempts=ceil(log(.005/6)/log1p(-test["reject"]*offer["original"])))
    survey = ruler.recover(live)
    points, _, _ = electric.register(survey, data, sorted(live))
    charts = dict(corners=survey.points, electric=points)
    control = {z: motion.compare(data, levels.mean(axis=0)/reference.TICKS, charts)
               for z, levels in banks["observers"].items()}
    return dict(manifest_sha256=bath.source.waves.step.PIN, active=len(live), modes=len(theta),
                cycles=signs["cycles"], scalar=scalar, field=result, settings=setting,
                transfer=test_pulse, control=control)


if __name__ == "__main__":
    print(json.dumps(experiment(), allow_nan=False, indent=2))
