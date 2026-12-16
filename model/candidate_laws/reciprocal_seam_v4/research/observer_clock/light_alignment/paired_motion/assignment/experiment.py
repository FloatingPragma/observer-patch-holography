"""Join the charge placement, port memories and shared field at the two homes."""

import json

import numpy as np
from scipy.sparse import diags

from .. import charge, electric, survey
from ..survey import screen_inputs, screen_patch
from . import circuits, pulse, records, turns


def experiment():
    data = survey.recover()
    first, tri, info = circuits.survey(data)
    local = records.compare(data, first[0], tri[0])
    lap = charge.kinetic(data, charge.rates(data, "relay"))
    homes = {}
    reference = None
    for home in data.homes:
        table, pad, _ = electric.network(data, home)
        prices = electric.price(table, np.ones(len(table)))[data.terminals]
        v, meta = charge.prepare(lap+diags(prices.mean(axis=1)))
        if reference is None:
            reference = v, prices
        np.testing.assert_allclose(v, reference[0], atol=1e-10, rtol=0)
        np.testing.assert_allclose(prices, reference[1], atol=1e-12, rtol=0)
        homes[home] = dict(column=meta, field_error=pad, echo=turns.echo(lap, prices, v),
                           three=pulse.sample(data, tri, v*v, table, pulse.THREE),
                           four=pulse.sample(data, first, v*v, table, pulse.FOUR))
    return dict(manifest=screen_inputs.MANIFEST, extract=screen_inputs.EXTRACT,
                contacts=screen_patch.PIN, arms=turns.commands(), stars=turns.stars(data),
                circuits=info, field=local, controls=pulse.compare(), homes=homes)


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2, allow_nan=False))
