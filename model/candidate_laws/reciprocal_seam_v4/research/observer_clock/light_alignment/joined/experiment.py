"""A common preparation for price, position, flight, rotation and interchange."""

import json

import numpy as np

from ..blank import reader, spectrum
from ..mobile import purchases
from . import motion, probe, records, sector, threshold


def switches(result, width, flat):
    """Predict actual switch records without supposing that the lowest line is occupied."""
    high, low = probe.CREDIT, reader.HIGH
    floor = result["lower"]
    mean = result["upper"]+width
    far = mean+result["remote_shift"]
    if not (low < floor <= mean <= far < high < result["raised_floor"]):
        raise ValueError("The shifted purchases are not distinguished")
    return dict(flat_low=reader.response(flat, width)["high_hit_floor"],
                low_refusal=True, high_floor=(high-mean)/(high-floor),
                far_floor=(high-far)/(high-floor), near_refusal=True,
                near_weight=(result["raised_floor"]-high)/threshold.RAISE,
                additional_interval=reader.remove_park(floor, mean, float(reader.leaf(0)[1]), width))


def experiment():
    chart, d, curl, graph, parks = purchases.survey()
    live = graph.copy()
    live.remove_nodes_from(parks)
    settings = {p: reader.calibrate(chart, d, curl, graph, live, p) for p in parks}
    memory = sector.prepare(live)
    data = sector.links(chart, live)
    theta, full = spectrum.axes(chart)
    alpha = full[data.index]
    del full
    result = threshold.evaluate(theta, alpha, data, live)
    flat = spectrum.scalar(theta, alpha, data.edges, len(live))
    flight = motion.first_neighbour(live, float(np.max(np.einsum("ij,ij->i", alpha, alpha))))
    del alpha
    readings = []
    for p, (base, span, _) in settings.items():
        if not (0 < base < 1.04 and 0 <= span < 3e-12):
            raise ValueError("Review the controller allowance")
        comparison = switches(result, float(span), flat)
        hit = comparison["high_floor"]*flight["first_flag"]*flight["neighbour"]
        readings.append(dict(park=p, base=float(base), width=float(span),
                             switch=comparison, joint_flight=hit))
    return dict(manifest_sha256=purchases.bath.source.waves.step.PIN,
                memory=memory, shortest=data.smallest,
                bridges=data.bridges, spectrum=result, flight=flight,
                readings=readings, labels=probe.experiment(live),
                fixed_stops=records.compare(chart, data.edges, theta))


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2, allow_nan=False))
