"""Check the charge clock against paid field, motion and a frozen source comparison."""

import argparse
from dataclasses import replace
import json

import numpy as np

from .. import survey
from ..assignment import pulse
from ..survey import screen_inputs, screen_patch
from . import field, read, recoil, tag, walk


def trial(data, electrical, setting, address, audit=False):
    f = electrical.prices[setting]
    model = walk.Clock(data, f)
    pair, line = model.solve(audit)
    v = pair[:, 0]
    ports = model.outputs()
    work = walk.voltage(model, ports, v)
    control = walk.voltage(model, ports, v, panels=32)
    line["agreement"] = abs(control["work"]-work["work"])
    if line["agreement"] > 1e-10 or abs(work["work"]-line["price"]) > 1e-10:
        raise ValueError("Check work decomposition")
    if setting != "booking":
        return dict(line=line, work=work)
    returns = walk.reflect(ports, v, (1, 16, 32))
    response = walk.gradient(model, data, pair, line["firing"])
    actual = walk.received(ports, data, v)
    del ports
    rng = np.random.default_rng([2026120202, address, int(max(electrical.weights))])
    record = read.clock(rng, work, returns, response, actual)
    back = electrical.cost/(2*len(f))
    switch = read.credit(line["price"], back, record["work"])
    signal, angles = tag.angular(model, data, pair)
    exchange = {}
    for name, protocol in (("triangle", pulse.THREE), ("four", pulse.FOUR)):
        result = tag.exchange(data, pair, signal, protocol)
        exchange[name] = dict(law=result, records=read.order(rng, result))
    motion = recoil.compare(model, data, v, record["work"], rng)
    return dict(line=line, work=work, returns=returns, gradient=response, kicks=actual,
                recoil=motion, record=record, purchase=switch, spin=angles, exchange=exchange)


def electric(data, model):
    return dict(obstruction=field.obstruction(data, model), local=field.local_bound(data, model),
                rows=tag.native(data, model),
                prices={k: [min(v), np.mean(v), max(v)] for k, v in model.prices.items()})


def run(audit=False):
    data = survey.recover()
    homes = {}
    for index, address in enumerate(data.homes):
        optical = index == 0
        active = data
        if optical:
            step = np.array([np.sqrt(3), 1., 1.])/2
            active = replace(data, positions=step*np.rint(data.optics/step))
        model = field.recover(active, optical)
        if optical:
            first = model
        else:
            for a, b in ((first.dipoles, model.dipoles),
                         (first.prices["booking"], model.prices["booking"])):
                np.testing.assert_allclose(a, b, rtol=0, atol=1e-11)
        homes[address] = trial(active, model, "booking", address, audit and optical)
    alternative = field.recover(data, False, singles=1)
    return dict(manifest=screen_inputs.MANIFEST, extract=screen_inputs.EXTRACT,
                contacts=screen_patch.PIN, copies=read.N, radius=read.RADIUS,
                homes=homes, field=electric(data, first), changed=electric(data, alternative),
                path=trial(data, model, "path", data.homes[1]),
                one=trial(data, alternative, "booking", data.homes[1]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true", help="check the spectral index")
    result = run(parser.parse_args().audit)
    print(json.dumps(result, allow_nan=False, default=lambda x: np.asarray(x).tolist()))
