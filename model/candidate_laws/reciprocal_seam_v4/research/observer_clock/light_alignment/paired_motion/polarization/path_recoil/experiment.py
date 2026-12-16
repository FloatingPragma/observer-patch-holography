"""Check both observer reconstructions, then replay the signed charge comparisons."""

import json

import numpy as np

from ... import survey
from .. import motion, transport
from ..fixed_fork import balance, fork
from ..rotated_chart import chart
from . import comparison, counter, recoil, tracking

TRAIN = dict(x=np.array([1., 0., 0.])/8, y=np.array([0., 1., 0.])/16)
TEST = dict(mixed=np.array([0., 2., 1.])/64, spatial=np.array([1., -2., 2.])/80)


def infer(records):
    a, b = [v["estimate"]["bias"] for v in records.values()]
    common = np.array([max(a[0], b[0]), min(a[1], b[1])])
    if not 0 < common[0] <= common[1]:
        raise ValueError("No common positive rest bias")
    return common


def trial(ports, home):
    links, gain = fork.capacity(ports.limit)
    tree = fork.Fork(links, None)
    short = fork.Fork(links-1, None)
    rng = np.random.default_rng([2026120202, home, 15])
    records = {key: recoil.train(counter.resolve(ports, k), tree, gain, rng)
               for key, k in TRAIN.items()}
    bias = infer(records)
    results = {}
    for key, k in TEST.items():
        plane = counter.resolve(ports, k)
        reverse = counter.resolve(ports, k, reverse=True)
        results[key] = dict(plane=plane.summary(),
                            **comparison.held(plane, reverse, tree, short, gain, bias, rng))
    # Independently address the two standing charges only after the predictions.
    rate = ports.weights.min()
    store = balance.measure(tree, gain, rate, rng)
    control = balance.measure(short, gain, rate, rng)
    for result in store["singles"].values():
        low, high = result["price"]
        if low > bias[1] or high < bias[0]:
            raise ValueError("The separate store disagrees with motion")
    for result in control["singles"].values():
        if result["price"][1] >= 0:
            raise ValueError("Check the altered trunk")
    # Independent readings after all forecasts and store tests, on fresh copies.
    for row in results.values():
        s = row["plane"]["rate"]
        interval = row["calibration"]["interval"]
        audit = comparison.audit_price(tree, gain, s, interval, bias, rng)
        if not all(recoil.contains(audit[k], 0.) for k in ("voltage", "mismatch")):
            raise ValueError("The charged prices require an additional term")
        offset = comparison.audit_price(tree, gain, s, interval, bias, rng, 1/fork.UNIT)
        if offset["voltage"][0] <= 0 or not recoil.contains(offset["voltage"], 1/fork.UNIT):
            raise ValueError("An opposite price shift escaped the parked comparisons")
        row.update(audit=audit, offset=offset)
    return dict(training=records, bias=bias, tests=results, stationary=store, shorter=control)


def run():
    data = survey.recover()
    records = dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                   contacts=survey.screen_patch.PIN, shots=motion.COPIES, homes={})
    first = None
    for j, home in enumerate(data.homes):
        part, _, census = chart.census(transport.build(data, optical=j == 0))
        if census["centre"] != 5854 or len(part.reports) != 299:
            raise ValueError("Check the reorientation domain")
        if first is None:
            first = part
        else:
            for field in ("positions", "targets", "directions", "reports", "weights"):
                np.testing.assert_array_equal(getattr(first, field), getattr(part, field))
        records["homes"][home] = trial(part, home)
    # Once on the verified common grid. The endpoint-only phase has a constant
    # null pair after rephasing the input and both readouts.
    records["ruler"] = counter.ruler(first)
    records["tracking"] = {}
    for label, k in {**TRAIN, **TEST}.items():
        endpoint = counter.coupled(first, k, endpoint=True)
        phase = np.tile(np.exp(-1j*(first.positions @ k)), 4)
        null = phase[:, None]*counter.constant(first)
        if max(np.linalg.norm(m @ null) for m in (endpoint, endpoint.conj().T)) > 1e-12:
            raise ValueError("Endpoint phase retained a response on the resting charge")
        records["tracking"][label] = tracking.follow(first, k)
    records["lost"] = tracking.sample(first, 2*TRAIN["y"])
    if records["lost"][2] > 1e-8:
        raise ValueError("Recheck the loss of the stationary projection")
    return records


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
